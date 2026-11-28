function rsindy_experiment(DA, MODEL, OBS, SINDY, out_file)
%RSINDY_EXPERIMENT  Run one twin experiment and save `results` to out_file.
%   DA, MODEL, OBS, SINDY are the settings built in run_all.m.
%
%   Paper method           SINDY flags
%   DA                     use_sindy = false
%   DA + PE                use_constant_pe (one constant c, estimated by the ETKF)
%   DA + RSINDy            use_sindy (pretrained correction, fixed coefficients)
%   DA + RSINDy + CE       + use_parameter_estimation (coefficients in the ETKF)
%   DA + RSINDy + CE + OL  + use_outerloop (monthly re-identification)
%
%   The truth is integrated with the missing dynamics of MODEL.hidden_case;
%   the forecast model is Lorenz-96 without them, plus the RSINDy correction
%   sum_j theta_ij phi_j(x). Coefficients are stored as (Nx, Nfeatures)
%   matrices; the estimated ones (theta_active_idx, linear indices) form the
%   parameter ensemble theta_ens (Ntheta_active, Ne).

  rng(12345); % Reproducible experiments

  l96_truth = @(x,t) lorenz96(x, MODEL.mdl_FF, t, MODEL.hidden_case);
  l96_human = @(x,t) lorenz96(x, MODEL.mdl_FF, t);
  Ne = DA.ens_size;
  Nx = MODEL.mdl_Nx;
  Ny = OBS.obs_nums;
  Nsteps = MODEL.exp_years*365*24*MODEL.mdl_1h/MODEL.mdl_dt; % Number of fine model-time samples in evaluation

  % Truth: past spinup and pretraining period, then evaluation from t = 0.
  [DATA.truth, DATA.pretrain_truth, DATA.pretrain_time, DATA.initial_pool] = ...
      generate_truth(MODEL, l96_truth, Nx, Nsteps, SINDY);

  use_constant_pe = SINDY.use_constant_pe;
  if use_constant_pe
    % DA + PE: dx_i/dt = f_i(x; F) + c, with one c shared by all variables.
    if ~(SINDY.use_sindy && SINDY.use_parameter_estimation) || SINDY.use_outerloop
      error('use_constant_pe requires use_sindy and PE, without Outer Loop.');
    end
    coeffs_total = zeros(Nx, 1);
    features = "1";
    % Draw the c ensemble without shifting the stream, so the initial ensemble
    % and observation noise are those of Conventional DA.
    rng_obs = rng;
  else
    [coeffs_total, features] = pretrain_sindy(DATA, MODEL, OBS, SINDY, l96_human);
  end

  forecast = initialize_forecast_model( ...
      coeffs_total, features, MODEL, SINDY, Ne);
  if use_constant_pe
    rng(rng_obs);
  end
  theta_active_mean = forecast.theta_active_mean;
  theta_ens         = forecast.theta_ens;
  Ntheta_active     = forecast.Ntheta_active;
  do_param_est      = forecast.do_param_est;

  [OBS, xf_ens, DATA, schedule] = initialize_da_cycle( ...
      OBS, DATA, MODEL, DA, SINDY, Nsteps, do_param_est, Ntheta_active);

  DATA.time     = (0:schedule.N_da-1) * OBS.obs_freq;
  DATA.obs      = nan(Ny, schedule.N_da);
  DATA.forecast = zeros(Nx, schedule.N_da);
  DATA.spread   = zeros(1, schedule.N_da);

  % Snapshots of the analysis mean and coefficients every snapshot_interval
  % cycles, used by the analysis scripts to restart free forecasts.
  snapshot_interval = 10;
  n_snap_alloc = ceil(schedule.N_da / snapshot_interval);
  snap_count = 0;
  snap_cycle = zeros(1, n_snap_alloc);
  snap_time = zeros(1, n_snap_alloc);
  snap_truth_idx = zeros(1, n_snap_alloc);
  snap_xa_mean = zeros(Nx, n_snap_alloc);
  snap_theta_full = cell(1, n_snap_alloc);   % sparse(Nx, Nfeatures), stable library columns
  snap_active_idx = cell(1, n_snap_alloc);
  % The feature library of pretraining is kept for all snapshots.
  if SINDY.use_sindy && ~isempty(features)
    canonical_feature_names = string(features(:));
  else
    canonical_feature_names = strings(0, 1);
  end

  %% DA cycle
  ttt = 0;
  outerloop_Ntheta_active = [];
  outerloop_history = struct('cycle', {}, 'Ntheta_active_before', {}, 'Ntheta_active_after', {});
  coeffs_history    = {};
  features_history  = {};
  residual_history  = {};
  for tt = 1:schedule.N_da

    % truth index at current DA cycle
    idx_t = (tt-1) * schedule.step_per_cycle + 1;

    clear tmp_*

    [coeffs_new, features_new, residual_new] = outerloop_update( ...
        tt, schedule, DATA, MODEL, SINDY, forecast);
    if ~isempty(coeffs_new)
      current_feature_names = string(features_new(:));
      if ~isequal(current_feature_names, canonical_feature_names)
        error(['Forecast snapshot feature-library mismatch at DA cycle %d: ', ...
               'feature count or ordering changed ', ...
               '(canonical %d features, Outer Loop %d features).'], ...
              tt, numel(canonical_feature_names), numel(current_feature_names));
      end
      n_theta_old = forecast.Ntheta_active;
      [forecast, theta_ens] = apply_outerloop_update( ...
          coeffs_new, features_new, forecast, MODEL, SINDY, theta_ens);
      outerloop_history(end+1).cycle = tt; %#ok<AGROW>
      outerloop_history(end).Ntheta_active_before = n_theta_old;
      outerloop_history(end).Ntheta_active_after = forecast.Ntheta_active;
      coeffs_history{end+1} = coeffs_new; %#ok<AGROW>
      features_history{end+1} = features_new; %#ok<AGROW>
      residual_history{end+1} = residual_new; %#ok<AGROW>
      theta_active_mean = forecast.theta_active_mean;
      if do_param_est && forecast.Ntheta_active ~= size(DATA.theta_mean, 1)
        old_tm = DATA.theta_mean;
        n_old  = size(old_tm, 1);
        DATA.theta_mean = nan(forecast.Ntheta_active, schedule.N_da);
        n_copy = min(n_old, forecast.Ntheta_active);
        DATA.theta_mean(1:n_copy, :) = old_tm(1:n_copy, :);
      end
      outerloop_Ntheta_active(end+1) = forecast.Ntheta_active; %#ok<AGROW>
    end

    % Observation for this DA cycle (dawindow = 1 only). The noise comes from
    % the single random stream. DA, DA + PE, and DA + RSINDy draw the same
    % noise; with CE, the coefficient-ensemble draws (initial, and new Outer
    % Loop terms) shift the stream, so the initial members and the noise
    % realization differ, with the same statistics.
    if DA.dawindow ~= 1
      error('Not implemented for dawindow > 1');
    end
    tmp_obs = OBS.H * DATA.truth(:, idx_t) + randn(Ny,1) * OBS.obs_stdv;
    tmp_input.obs = tmp_obs;
    tmp_input.hx = OBS.H * xf_ens;
    tmp_input.Ne       = Ne;
    tmp_input.ETKF_rho = DA.inf_ETKF;
    tmp_input.xf_ens   = xf_ens;
    tmp_input.obs_stdv = OBS.obs_stdv;
    % The coefficient ensemble is updated with the state only when estimated.
    tmp_theta_f_ens = [];
    if do_param_est
      tmp_input.theta_ens = theta_ens;
      tmp_theta_f_ens = theta_ens;
    end
    [xa_ens, theta_a_ens] = etkf(tmp_input);

    % Coefficient relaxation (RTPP, then learning rate)
    if do_param_est && ~isempty(theta_a_ens)
      if SINDY.theta_rtpp == 0.0
        theta_ens = theta_a_ens;
      else
        theta_ens = apply_inflation( ...
            theta_a_ens, tmp_theta_f_ens, SINDY.theta_rtpp, 'rtpp');
      end
      theta_ens = apply_inflation( ...
          theta_ens, tmp_theta_f_ens, SINDY.theta_learning_rate, 'learning_rate');
      if ~isempty(forecast.common_param_groups)
        theta_ens = tie_common_theta_rows(theta_ens, forecast.common_param_groups);
        forecast.theta_ens = theta_ens;
      end
    end

    % State inflation (RTPP, then RTPS)
    xa_ens = apply_inflation(xa_ens, xf_ens, DA.inf_rtpp, 'rtpp');
    xa_ens = apply_inflation(xa_ens, xf_ens, DA.inf_rtps, 'rtps');

    if do_param_est
      tmp_theta_mean_diag = mean(theta_ens, 2);
      tmp_theta_std_diag  = std(theta_ens, 0, 2);
      DATA.theta_mean(:,tt)      = mean(theta_ens, 2);
      DATA.theta_change_norm(tt) = norm(tmp_theta_mean_diag - theta_active_mean);
      DATA.theta_std_mean(tt)    = mean(tmp_theta_std_diag);
    end

    DATA.analysis(:,tt) = mean(xa_ens, 2);

    % Spatial RMSE of forecast/analysis ensemble means at this cycle.
    tmp_xf_mean = mean(xf_ens,2);
    tmp_xa_mean = mean(xa_ens,2);
    DATA.rmse_xf(tt) = sqrt(mean((DATA.truth(:,idx_t) - tmp_xf_mean).^2));
    DATA.rmse_xa(tt) = sqrt(mean((DATA.truth(:,idx_t) - tmp_xa_mean).^2));

    DATA.obs(:, tt)      = tmp_obs;
    DATA.forecast(:, tt) = tmp_xf_mean;
    DATA.spread(tt)      = mean(std(xa_ens, 0, 2));

    if mod(tt, snapshot_interval) == 0
      snap_count = snap_count + 1;
      snap_cycle(snap_count) = tt;
      snap_time(snap_count) = DATA.time(tt);
      snap_truth_idx(snap_count) = idx_t;
      snap_xa_mean(:, snap_count) = tmp_xa_mean;
      if SINDY.use_sindy && ~isempty(forecast.theta_full_vec)
        tmp_theta_full_vec = forecast.theta_full_vec;
        if do_param_est && ~isempty(theta_ens)
          tmp_theta_full_vec(forecast.theta_active_idx) = mean(theta_ens, 2);
        end
        snap_theta_full{snap_count} = sparse(reshape( ...
            tmp_theta_full_vec, Nx, forecast.Nfeatures));
        snap_active_idx{snap_count} = forecast.theta_active_idx(:);
      else
        snap_theta_full{snap_count} = sparse(Nx, 0);
        snap_active_idx{snap_count} = [];
      end
    end

    xf_ens = forecast_ensemble(xa_ens, theta_ens, forecast, MODEL, Ne, Nx, schedule.step_per_cycle, ttt);

    ttt = ttt + OBS.obs_freq;

    clear xa_ens tmp_*

    if SINDY.use_sindy
      fprintf('Cycle %d/%d | RMSE analysis: %.6f | forecast: %.6f | Equation terms: %d | Shared PE coefficients: %d\n', ...
          tt, schedule.N_da, DATA.rmse_xa(tt), DATA.rmse_xf(tt), ...
          forecast.Ncommon_terms, forecast.Ntheta_shared);
    else
      fprintf('tt/All: %d/%d  |  RMSE_xa: %f, RMSE_xf: %f\n', ...
              tt, schedule.N_da, DATA.rmse_xa(tt), DATA.rmse_xf(tt));
    end

    unstable = any(~isfinite(xf_ens(:))) || any(abs(xf_ens(:)) > 1e5) ...
            || ~isfinite(DATA.rmse_xa(tt)) || abs(DATA.rmse_xa(tt)) > 1e3 ...
            || ~isfinite(DATA.rmse_xf(tt)) || abs(DATA.rmse_xf(tt)) > 1e3;
    if do_param_est && ~isempty(theta_ens)
      unstable = unstable || any(~isfinite(theta_ens(:))) || any(abs(theta_ens(:)) > 1e10);
    end
    if unstable
      fprintf('Numerical instability detected at DA cycle %d. Terminating early.\n', tt);
      if tt < schedule.N_da
        DATA.rmse_xa(tt+1:end) = NaN;
        DATA.rmse_xf(tt+1:end) = NaN;
        DATA.analysis(:, tt+1:end) = NaN;
        DATA.forecast(:, tt+1:end) = NaN;
        DATA.obs(:, tt+1:end) = NaN;
        DATA.spread(tt+1:end) = NaN;
        if do_param_est
          DATA.theta_mean(:, tt+1:end) = NaN;
          DATA.theta_change_norm(tt+1:end) = NaN;
          DATA.theta_std_mean(tt+1:end) = NaN;
        end
      end
      break;
    end
  end
  disp('-----')
  spinup_skip = 2000; % Average cycles 2001 onward; NaN if no cycles remain.
  fprintf('Mean RMSE (after %d-cycle spinup): %f\n', spinup_skip, ...
          mean(DATA.rmse_xa(spinup_skip+1:end)));
  if SINDY.use_sindy
    display_features = features;
    if isfield(forecast, 'features'), display_features = forecast.features; end
    print_common_model(forecast, display_features, theta_ens, ...
        'Final common correction equation');
  else
    fprintf('Final active parameters : %d / %d (%.2f%%)\n', ...
        forecast.Ntheta_active, ...
        numel(forecast.theta_full_vec), ...
        100 * forecast.Ntheta_active / numel(forecast.theta_full_vec));
    if ~isempty(outerloop_Ntheta_active)
      fprintf('Outer Loop active parameters: [%s]\n', num2str(outerloop_Ntheta_active));
    end
  end

  da_idx = (0:schedule.N_da-1) * schedule.step_per_cycle + 1;

  results.time              = DATA.time;
  results.truth             = DATA.truth(:, da_idx);
  results.obs               = DATA.obs;
  results.xf_mean           = DATA.forecast;
  results.xa_mean           = DATA.analysis;
  results.rmse              = DATA.rmse_xa;
  results.rmse_forecast     = DATA.rmse_xf;
  results.rmse_analysis     = DATA.rmse_xa;
  results.spread            = DATA.spread;
  if do_param_est
    results.theta_mean        = DATA.theta_mean;
    results.theta_ens         = theta_ens;
    results.theta_change_norm = DATA.theta_change_norm;
    results.theta_std_mean    = DATA.theta_std_mean;
  else
    results.theta_mean        = [];
    results.theta_ens         = [];
    results.theta_change_norm = [];
    results.theta_std_mean    = [];
  end
  if isfield(forecast, 'features') && ~isempty(forecast.features)
    results.feature_names = forecast.features;
  else
    results.feature_names = features;
  end
  results.active_parameters = forecast.theta_active_idx;
  results.outerloop_history = outerloop_history;
  results.coeffs_history    = coeffs_history;
  results.features_history  = features_history;
  results.residual_history  = residual_history;
  fs = struct();
  fs.interval      = snapshot_interval;
  fs.cycle         = snap_cycle(1:snap_count);
  fs.time          = snap_time(1:snap_count);
  fs.truth_idx     = snap_truth_idx(1:snap_count);
  fs.xa_mean       = snap_xa_mean(:, 1:snap_count);
  fs.theta_full    = snap_theta_full(1:snap_count);   % cell of sparse(Nx,Nfeatures)
  fs.active_idx    = snap_active_idx(1:snap_count);   % cell of column vectors
  fs.feature_names = cellstr(canonical_feature_names);
  results.forecast_snapshots = fs;
  results.DA                = DA;
  results.MODEL             = MODEL;
  results.case_definition_version = 6; % Case C: 270/810/1260-day onsets, neighbor-product third term.
  results.pretrain_time_range = DATA.pretrain_time([1,end]);
  results.OBS               = OBS;
  results.SINDY             = SINDY;

  save(out_file, 'results');
end

%% Truth and DA cycle

function [truth, pretrain_truth, pretrain_time, initial_pool] = ...
    generate_truth(MODEL, l96_truth, Nx, Nsteps, SINDY)
% Continuous spinup -> negative-time training -> evaluation from t=0.
% Case C's new term is exactly zero throughout spinup and training.
model_day = 24 * MODEL.mdl_1h;
n_train = round(SINDY.pretrain_months * 30 * model_day / MODEL.mdl_dt);
if ~(isscalar(n_train) && isfinite(n_train) && n_train >= 3)
  error('Pretraining requires at least three time samples.');
end
t_train = -n_train * MODEL.mdl_dt;
n_spinup = 10000;
t_spinup = t_train - (n_spinup-1)*MODEL.mdl_dt;
initial_pool = integrate_model_trajectory( ...
    l96_truth, randn(Nx,1), t_spinup, MODEL.mdl_dt, n_spinup);
training = integrate_model_trajectory( ...
    l96_truth, initial_pool(:,end), t_train, MODEL.mdl_dt, n_train+1);
pretrain_truth = training(:,1:end-1);
pretrain_time = (-n_train:-1)*MODEL.mdl_dt;
truth = integrate_model_trajectory(l96_truth, training(:,end), 0, MODEL.mdl_dt, Nsteps);
if any(~isfinite(initial_pool(:))) || any(~isfinite(training(:))) || any(~isfinite(truth(:)))
  error('Truth integration diverged during spinup, training, or evaluation (Case %s).', MODEL.hidden_case);
end
% Draw DA initial members only from the end of the past spinup trajectory.
initial_pool = initial_pool(:, max(1,end-1999):end);
fprintf('Truth integration OK: max|x| = %g over %d evaluation steps.\n', max(abs(truth(:))), Nsteps);
fprintf('Pretraining: %.2f to %.2f days; evaluation starts at day 0.\n', ...
    pretrain_time(1)/model_day, pretrain_time(end)/model_day);
end

function [OBS, xf_ens, DATA, schedule] = initialize_da_cycle( ...
    OBS, DATA, MODEL, DA, SINDY, Nsteps, do_param_est, Ntheta_active)
% Observation operator, DA schedule, initial ensemble, and preallocation.

Ne = DA.ens_size;
Nx = MODEL.mdl_Nx;
Ny = OBS.obs_nums;

% Every other variable (Ny = 20) or all variables (Ny = 40) are observed.
OBS.H = zeros(Ny,Nx);
if Ny == 20
  tmp_obs_points = 1:2:Nx;
elseif Ny == 40
  tmp_obs_points = 1:Nx;
else
  error('Not implemented');
end
for ii = 1:Ny
  OBS.H(ii,tmp_obs_points(ii)) = 1;
end

% DATA.truth is stored every mdl_dt; one DA cycle advances obs_freq.
step_per_cycle = round(OBS.obs_freq / MODEL.mdl_dt);
if abs(step_per_cycle*MODEL.mdl_dt - OBS.obs_freq) > 1e-12
  error('OBS.obs_freq (%g) is not an integer multiple of MODEL.mdl_dt (%g).', ...
        OBS.obs_freq, MODEL.mdl_dt);
end

N_da = floor((Nsteps - 1) / step_per_cycle) + 1;

% Outer Loop period and training window (1 day = 0.2 model time units)
outerloop_steps  = round(SINDY.outerloop_months * 30 * 0.2 / OBS.obs_freq);
outerloop_window = round(SINDY.outerloop_window_months * 30 * 0.2 / MODEL.mdl_dt);

schedule.step_per_cycle   = step_per_cycle;
schedule.N_da             = N_da;
schedule.outerloop_steps  = outerloop_steps;
schedule.outerloop_window = outerloop_window;

% Initial members come from past spinup, never future evaluation states.
tmp_nums = randperm(size(DATA.initial_pool,2), Ne);
xf_ens = zeros(Nx, Ne);
for kk = 1:Ne
  xf_ens(:,kk) = DATA.initial_pool(:,tmp_nums(kk));
end

DATA.rmse_xf        = zeros(1, N_da);
DATA.rmse_xa        = zeros(1, N_da);
DATA.analysis       = zeros(Nx, N_da);

% Coefficient diagnostics: theta_change_norm is the distance of the
% ensemble mean from the identified coefficients; theta_std_mean is the
% mean ensemble spread over the estimated coefficients.
if do_param_est
  DATA.theta_change_norm = zeros(1, N_da);
  DATA.theta_std_mean    = zeros(1, N_da);
  DATA.theta_mean        = zeros(Ntheta_active, N_da);
end
end

function [xa, theta_a] = etkf(input)
% ETKF analysis with multiplicative inflation ETKF_rho. The ensemble
% transform W computed from the state is also applied to the coefficient
% ensemble (augmented state) when input.theta_ens is given; else theta_a = [].
Ne = input.Ne;

hx = input.hx;
y  = input.obs;

hxm = mean(hx,2);
hxp = hx - hxm;

ETKF_rho = input.ETKF_rho;
dep = y - hxm;

x  = input.xf_ens;
xm = mean(x,2);
xp = x - xm;

CCC = hxp' / input.obs_stdv^2;

A = (Ne - 1) / ETKF_rho * eye(Ne) + CCC * hxp;

wa = A \ (CCC * dep);

[U,D] = eig(A);
Dinv = 1 ./ diag(D);
dWa = U * diag(sqrt((Ne-1) * Dinv)) * U';

W = dWa + wa;

xa = xm + xp * W;

if isfield(input, 'theta_ens') && ~isempty(input.theta_ens)
  theta_ens = input.theta_ens;
  if size(theta_ens,2) ~= Ne
    error(['etkf: theta_ens must have Ne (%d) columns, got %d. ', ...
           'Expected shape (Ntheta, Ne).'], ...
           Ne, size(theta_ens,2));
  end
  theta_m = mean(theta_ens,2);
  theta_p = theta_ens - theta_m;
  theta_a = theta_m + theta_p * W;
else
  theta_a = [];
end
end

function xa_ens = apply_inflation(xa_ens, xf_ens, coef, infl_type)
% 'rtpp': relaxation to prior perturbations; 'rtps': relaxation to prior
% spread; 'learning_rate': xf + coef * (xa - xf).
switch infl_type
  case 'rtpp'
    tmp_xam = mean(xa_ens, 2);
    tmp_Ap  = xa_ens - tmp_xam;
    tmp_Fp  = xf_ens - mean(xf_ens, 2);
    tmp_Ap = (1 - coef) * tmp_Ap + coef * tmp_Fp;
    xa_ens = tmp_xam + tmp_Ap;

  case 'rtps'
    tmp_xam = mean(xa_ens, 2);
    tmp_Ap  = xa_ens - tmp_xam;
    tmp_Fp  = xf_ens - mean(xf_ens, 2);
    tmp_sigma_f = std(tmp_Fp, 0, 2);
    tmp_sigma_a = std(tmp_Ap, 0, 2);
    tmp_inflate = ones(size(xa_ens, 1), 1);
    tmp_mask = tmp_sigma_a > 0;
    tmp_inflate(tmp_mask) = 1 + coef * ...
        (tmp_sigma_f(tmp_mask) - tmp_sigma_a(tmp_mask)) ./ tmp_sigma_a(tmp_mask);
    tmp_Ap = bsxfun(@times, tmp_inflate, tmp_Ap);
    xa_ens = tmp_xam + tmp_Ap;

  case 'learning_rate'
    xa_ens = xf_ens + coef * (xa_ens - xf_ens);

  otherwise
    error('apply_inflation: unknown infl_type ''%s''.', infl_type);
end
end

function xf_ens = forecast_ensemble(xa_ens, theta_ens, forecast, MODEL, Ne, Nx, step_per_cycle, ttt)
% Advance every member by one DA cycle. With coefficient estimation each
% member integrates with its own coefficients (theta_ens(:,ii) scattered
% into theta_full_vec); otherwise all members use forecast.l96_forecast.
do_param_est     = forecast.do_param_est;
theta_full_vec   = forecast.theta_full_vec;
theta_active_idx = forecast.theta_active_idx;
Nfeatures        = forecast.Nfeatures;
sindy_terms      = forecast.sindy_terms;
l96_forecast     = forecast.l96_forecast;

xf_ens = zeros(size(xa_ens));
for ii = 1:Ne
  tmp_state = xa_ens(:,ii);
  if do_param_est
    tmp_full_vec_ii = theta_full_vec;
    tmp_full_vec_ii(theta_active_idx) = theta_ens(:,ii);
    coeffs_ii = reshape(tmp_full_vec_ii, Nx, Nfeatures);
    f_ii = @(x,t) lorenz96(x, MODEL.mdl_FF, t, 'X', coeffs_ii, sindy_terms);
  else
    f_ii = l96_forecast;
  end
  traj = integrate_model_trajectory(f_ii, tmp_state, ttt, MODEL.mdl_dt, step_per_cycle + 1);
  xf_ens(:,ii) = traj(:,end);
end
end

%% RSINDy: pretraining and Outer Loop

function [coeffs_total, features] = pretrain_sindy(DATA, MODEL, OBS, SINDY, l96_human)
% Identify the initial correction on the past truth segment, perturbed with
% observation-size noise. The evaluation truth (t >= 0) is never used.

coeffs_total = [];
features = [];
if SINDY.use_sindy

  traj_truth = DATA.pretrain_truth;
  train_time = DATA.pretrain_time(:).';
  if numel(train_time) < 3 || size(traj_truth, 2) ~= numel(train_time) ...
      || size(traj_truth, 1) ~= MODEL.mdl_Nx ...
      || any(~isfinite(traj_truth(:))) || any(~isfinite(train_time))
    error('pretrain_sindy:invalidData', ...
        'Pretraining needs matching finite states and times, with at least three samples.');
  end
  time_tol = 1e-8;
  step_index = round(train_time / MODEL.mdl_dt);
  if any(train_time >= 0) ...
      || any(abs(train_time / MODEL.mdl_dt - step_index) > time_tol) ...
      || any(diff(step_index) ~= 1) || step_index(end) ~= -1
    error('pretrain_sindy:invalidTime', ...
        'Pretraining must use consecutive model steps ending at -mdl_dt, strictly before evaluation.');
  end
  idx_start = step_index(1) + 1;

  % The pretraining noise must not shift the stream used by the DA cycle,
  % so the generator state is restored when this function returns.
  rng_sindy = rng;
  restore_rng = onCleanup(@() rng(rng_sindy));
  traj_ref = traj_truth + randn(size(traj_truth)) * OBS.obs_stdv;
  traj_mdl = integrate_model_trajectory( ...
      l96_human, traj_truth(:,1), (idx_start - 1) * MODEL.mdl_dt, MODEL.mdl_dt, size(traj_truth, 2));
  sindy_cfg = struct( ...
      'model_rhs', l96_human, ...
      'mdl_dt', MODEL.mdl_dt, ...
      't_index_start', idx_start, ...
      'local_radius', SINDY.local_radius, ...
      'poly_degree', SINDY.poly_degree, ...
      'sindy_threshold', SINDY.sindy_threshold, ...
      'sindy_alpha', SINDY.sindy_alpha, ...
      'common_selection_rate', SINDY.common_selection_rate);

  [coeffs_new, features, ~, term_info] = rsindy_identify_structure(traj_ref, traj_mdl, sindy_cfg);
  print_common_terms(term_info, SINDY.common_selection_rate, MODEL.mdl_Nx);

  % The identified coefficients are the initial values; the Outer Loop
  % learning rate does not apply here.
  coeffs_total = coeffs_new;

end
end

function [coeffs_new, features_new, residual_new] = outerloop_update(tt, schedule, DATA, MODEL, SINDY, forecast)
% Every outerloop_steps cycles, re-identify the residual on the analysis
% means of the last window (no added noise), relative to the current model
% (ensemble-mean coefficients at the end of the window).

coeffs_new    = [];
features_new  = [];
residual_new  = [];
if SINDY.use_sindy && SINDY.use_outerloop && tt > 1 && mod(tt - 1, schedule.outerloop_steps) == 0
  fprintf('=== Outer Loop at DA cycle %d ===\n', tt);
  window_da = max(1, round(schedule.outerloop_window / schedule.step_per_cycle));
  tt_end   = tt - 1;
  tt_start = max(1, tt_end - window_da + 1);
  fprintf('Outer Loop SINDy window: DA cycles %d:%d (%d cycles)\n', ...
          tt_start, tt_end, tt_end - tt_start + 1);
  traj_ref  = DATA.analysis(:, tt_start:tt_end);
  idx_start = (tt_start - 1) * schedule.step_per_cycle + 1;
  if forecast.do_param_est
    tmp_full_vec = forecast.theta_full_vec;
    tmp_full_vec(forecast.theta_active_idx) = DATA.theta_mean(:, tt_end);
    coeffs = reshape(tmp_full_vec, MODEL.mdl_Nx, forecast.Nfeatures);
    l96_current = @(x,t) lorenz96( ...
        x, MODEL.mdl_FF, t, 'X', coeffs, forecast.sindy_terms);
  else
    l96_current = forecast.l96_forecast;
  end
  rng_sindy = rng;
  traj_mdl = integrate_model_trajectory( ...
      l96_current, traj_ref(:,1), (idx_start - 1) * MODEL.mdl_dt, MODEL.mdl_dt, size(traj_ref, 2));
  sindy_cfg = struct( ...
      'model_rhs', l96_current, ...
      'mdl_dt', MODEL.mdl_dt, ...
      't_index_start', idx_start, ...
      'local_radius', SINDY.local_radius, ...
      'poly_degree', SINDY.poly_degree, ...
      'sindy_threshold', SINDY.sindy_threshold, ...
      'sindy_alpha', SINDY.sindy_alpha, ...
      'common_selection_rate', SINDY.common_selection_rate);

  [coeffs_new, features_new, residual_new, term_info] = rsindy_identify_structure(traj_ref, traj_mdl, sindy_cfg);
  print_common_terms(term_info, SINDY.common_selection_rate, MODEL.mdl_Nx);
  rng(rng_sindy);
end
end

function [forecast, theta_ens] = apply_outerloop_update( ...
    coeffs_new, features_new, forecast, MODEL, SINDY, theta_ens)
% Apply the re-identified residual correction to the current coefficients
% (ensemble mean for estimated ones, stored value for fixed ones).
% Existing selected terms get lr * increment; new terms take the identified
% value; unselected terms are kept unless below prune_threshold.
% Retained ensemble rows keep their member deviations around the new mean;
% newly active groups get one shared ensemble draw per term.

prune_threshold = SINDY.prune_threshold;

old_active_idx   = forecast.theta_active_idx;
theta_before_ol  = forecast.theta_full_mean;
if forecast.do_param_est && ~isempty(theta_ens)
  if size(theta_ens, 1) ~= numel(old_active_idx)
    error('apply_outerloop_update: theta_ens rows must match active coefficients.');
  end
  theta_before_ol(old_active_idx) = mean(theta_ens, 2);
end

forecast.features = features_new;

forecast.theta_full_mean = update_support( ...
    theta_before_ol, coeffs_new, SINDY);

forecast.theta_full_vec = forecast.theta_full_mean(:);

theta_active_mask          = abs(forecast.theta_full_vec) > prune_threshold;
forecast.theta_active_idx  = find(theta_active_mask);
forecast.theta_active_mean = forecast.theta_full_vec(forecast.theta_active_idx);
forecast.Ntheta_active     = numel(forecast.theta_active_mean);

% isempty(zeros(0, Ne)) is true, so an ensemble with no active rows must
% still be rebuilt when a later Outer Loop adopts terms.
if forecast.do_param_est
  new_active_idx = forecast.theta_active_idx;
  Ne = ensemble_size(theta_ens, forecast);
  new_theta_ens = zeros(numel(new_active_idx), Ne);

  rows_match = size(theta_ens, 1) == numel(old_active_idx) && size(theta_ens, 2) == Ne;
  if rows_match
    [~, ia_old, ia_new] = intersect(old_active_idx, new_active_idx, 'stable');
  else
    ia_old = zeros(0, 1);
    ia_new = zeros(0, 1);
  end
  if ~isempty(ia_old)
    old_pert = theta_ens(ia_old, :) - mean(theta_ens(ia_old, :), 2);
    new_theta_ens(ia_new, :) = forecast.theta_active_mean(ia_new) + old_pert;
  end
  theta_ens = new_theta_ens;

  kept_rows = false(numel(forecast.theta_active_idx), 1);
  kept_rows(ia_new) = true;
  [theta_ens, groups] = share_common_theta_ens( ...
      theta_ens, forecast.theta_full_mean, features_new, ...
      forecast.theta_active_idx, SINDY, kept_rows);
  forecast.common_param_groups = groups;
  forecast.theta_ens = theta_ens;
end

forecast.Nfeatures   = size(forecast.theta_full_mean, 2);
forecast.sindy_terms = parse_sindy_features(features_new, MODEL.mdl_Nx);

theta_full_mean = forecast.theta_full_mean;
sindy_terms     = forecast.sindy_terms;
forecast.l96_forecast = @(x,t) lorenz96( ...
    x, MODEL.mdl_FF, t, 'X', theta_full_mean, sindy_terms);

[forecast.Ncommon_terms, forecast.Ntheta_shared] = print_common_model( ...
    forecast, features_new, theta_ens, 'Common correction after Outer Loop');
end

function Ne = ensemble_size(theta_ens, forecast)
Ne = size(theta_ens, 2);
if Ne > 0
  return;
end
Ne = forecast.ens_size;
if ~(isscalar(Ne) && Ne > 0 && Ne == floor(Ne))
  error(['apply_outerloop_update: cannot recover the ensemble ', ...
         'size from an empty theta_ens.']);
end
end

function theta_out = update_support(theta_before, coeffs_new, SINDY)
prune_threshold = SINDY.prune_threshold;
sindy_threshold = SINDY.sindy_threshold;
lr_existing     = SINDY.outerloop_learning_rate;
if isempty(coeffs_new)
  theta_out = theta_before;
  return;
end

if ~isequal(size(theta_before), size(coeffs_new))
  error(['apply_outerloop_update: size mismatch between ', ...
         'theta_before (%s) and coeffs_new (%s).'], ...
        mat2str(size(theta_before)), mat2str(size(coeffs_new)));
end

sz = size(theta_before);
theta_before_vec = theta_before(:);
coeffs_vec       = coeffs_new(:);

old_active = abs(theta_before_vec) > prune_threshold;
selected   = abs(coeffs_vec) > sindy_threshold;

existing_selected = old_active & selected;
new_selected      = ~old_active & selected;

theta_vec = theta_before_vec;
theta_vec(existing_selected) = ...
    theta_before_vec(existing_selected) + lr_existing * coeffs_vec(existing_selected);
theta_vec(new_selected) = coeffs_vec(new_selected);

% Prune only non-selected terms; never drop same-cycle selected support.
prune_mask = ~selected & abs(theta_vec) < prune_threshold;
theta_vec(prune_mask) = 0;

theta_out = reshape(theta_vec, sz);
end

%% RSINDy: forecast model and coefficient ensemble

function forecast = initialize_forecast_model( ...
    coeffs_total, features, MODEL, SINDY, Ne)
% theta_full_mean (Nx, Nfeatures) / theta_full_vec: all coefficients,
% including fixed ones. With CE, coefficients above prune_threshold are
% estimated (theta_active_idx); each member has its own values, shared by
% all grid points. Without CE, coefficients change only in the Outer Loop.

Nx = MODEL.mdl_Nx;

if SINDY.use_sindy
  sindy_terms     = parse_sindy_features(features, Nx);
  theta_full_mean = coeffs_total;                  % (Nx, Nfeatures)
  Nfeatures       = size(theta_full_mean, 2);
  theta_full_vec  = theta_full_mean(:);            % (Nx*Nfeatures, 1)

  % With CE, forecast_ensemble builds per-member models instead.
  l96_forecast = @(x,t) lorenz96(x, MODEL.mdl_FF, t, 'X', theta_full_mean, sindy_terms);

  if SINDY.use_parameter_estimation
    theta_active_mask = abs(theta_full_vec) > SINDY.prune_threshold;
    if SINDY.use_constant_pe
      % The constant c starts at 0, below prune_threshold, but is always estimated.
      theta_active_mask(:) = true;
    end
    theta_active_idx  = find(theta_active_mask);
    theta_active_mean = theta_full_vec(theta_active_idx);
    Ntheta_active     = numel(theta_active_mean);

    % One estimated coefficient per relative term: the same ensemble row is
    % copied to every grid point, so the correction stays homogeneous.
    [theta_ens, common_param_groups] = share_common_theta_ens( ...
        [], theta_full_mean, features, theta_active_idx, SINDY, [], Ne);
    fprintf('Mode: SINDy + online parameter estimation (common coefficients).\n');
  else
    common_param_groups = {};
    theta_active_idx  = [];
    theta_active_mean = [];
    theta_ens         = [];
    Ntheta_active     = 0;
    fprintf('Mode: SINDy correction with FROZEN coefficients (no parameter estimation).\n');
  end
else
  common_param_groups = {};
  sindy_terms       = [];
  theta_full_mean   = [];
  theta_full_vec    = [];
  theta_active_idx  = [];
  theta_active_mean = [];
  theta_ens         = [];
  Nfeatures         = 0;
  Ntheta_active     = 0;
  l96_forecast      = @(x,t) lorenz96(x, MODEL.mdl_FF, t);
  fprintf('Mode: Human model only (SINDy disabled).\n');
end

do_param_est = SINDY.use_sindy && SINDY.use_parameter_estimation;

forecast.l96_forecast         = l96_forecast;
forecast.sindy_terms          = sindy_terms;
forecast.theta_full_mean      = theta_full_mean;
forecast.theta_full_vec       = theta_full_vec;
forecast.theta_active_idx     = theta_active_idx;
forecast.theta_active_mean    = theta_active_mean;
forecast.theta_ens            = theta_ens;
forecast.Nfeatures            = Nfeatures;
forecast.Ntheta_active        = Ntheta_active;
forecast.do_param_est         = do_param_est;
forecast.common_param_groups  = common_param_groups;
forecast.ens_size             = Ne;
if SINDY.use_sindy
  [forecast.Ncommon_terms, forecast.Ntheta_shared] = print_common_model( ...
      forecast, features, theta_ens, 'Initial common correction equation');
end
end

function [theta_ens, groups] = share_common_theta_ens( ...
    theta_ens, coeffs, features, active_idx, SINDY, kept_rows, Ne)
% One ensemble row per common coefficient. A group with a kept row copies
% that shared ensemble to all its rows; a group without one gets a new
% draw with zero ensemble mean perturbation, copied to all its rows.
% Pass theta_ens = [] and kept_rows = [] (with Ne) to initialize.

groups = common_param_groups(coeffs, features, active_idx);
theta_active_mean = coeffs(active_idx);
theta_active_mean = theta_active_mean(:);
N = numel(theta_active_mean);
if N == 0
  n_ens = size(theta_ens, 2);
  if n_ens == 0 && nargin >= 7 && ~isempty(Ne)
    n_ens = Ne;
  end
  theta_ens = zeros(0, n_ens);
  return;
end
if isempty(theta_ens)
  if nargin < 7 || isempty(Ne)
    error('share_common_theta_ens: Ne is required when theta_ens is empty.');
  end
  theta_ens = zeros(N, Ne);
  kept_rows = false(N, 1);
else
  Ne = size(theta_ens, 2);
  if size(theta_ens, 1) ~= N
    error(['share_common_theta_ens: theta_ens has %d rows, ', ...
           'theta_active_mean has %d.'], size(theta_ens, 1), N);
  end
  if nargin < 6 || isempty(kept_rows)
    kept_rows = false(N, 1);
  end
end
kept_rows = logical(kept_rows(:));
if numel(kept_rows) ~= N
  error('share_common_theta_ens: kept_rows must have one flag per parameter.');
end

for g = 1:numel(groups)
  rows = groups{g}(:);
  kept = rows(kept_rows(rows));
  if isempty(kept)
    mu = mean(theta_active_mean(rows));
    theta_std = max(SINDY.theta_spread * abs(mu), SINDY.theta_abs_spread);
    pert = theta_std .* randn(1, Ne);
    pert = pert - mean(pert);
    theta_ens(rows, :) = repmat(mu + pert, numel(rows), 1);
  else
    shared = mean(theta_ens(kept, :), 1);
    theta_ens(rows, :) = repmat(shared, numel(rows), 1);
  end
end
end

function groups = common_param_groups(coeffs, features, active_idx)
% Each cell lists the positions in active_idx (linear indices into
% coeffs(:)) that are the same relative monomial, i.e. one common coefficient.

if isempty(active_idx)
  groups = {};
  return;
end

Nx = size(coeffs, 1);
active_idx = active_idx(:);
sindy_terms = parse_sindy_features(string(features(:)), Nx);
if any(active_idx < 1 | active_idx > numel(coeffs) | active_idx ~= floor(active_idx))
  error('common_param_groups: active_idx must be in-range linear indices.');
end

buckets = containers.Map('KeyType', 'char', 'ValueType', 'any');
for p = 1:numel(active_idx)
  lin = active_idx(p);
  grid_i = mod(lin - 1, Nx) + 1;
  feat_j = floor((lin - 1) / Nx) + 1;
  key = relative_key( ...
      sindy_terms(feat_j).indices, sindy_terms(feat_j).powers, grid_i, Nx);
  if isKey(buckets, key)
    rows = buckets(key);
    rows(end + 1) = p; %#ok<AGROW>
    buckets(key) = rows;
  else
    buckets(key) = p;
  end
end

keys = sort(buckets.keys);
groups = cell(numel(keys), 1);
seen = false(numel(active_idx), 1);
for k = 1:numel(keys)
  rows = buckets(keys{k});
  rows = rows(:);
  if any(seen(rows))
    error(['common_param_groups: relative term "%s" repeats an ', ...
           'active coefficient.'], keys{k});
  end
  seen(rows) = true;
  groups{k} = rows;
end
if ~all(seen)
  error('common_param_groups: some active coefficients were not grouped.');
end
end

function key = relative_key(indices, powers, grid_i, Nx)
offsets = mod(double(indices) - grid_i, Nx);
[idx_c, pow_c] = canonicalize(offsets, powers);
if isempty(idx_c)
  key = '1';
  return;
end
parts = cell(1, numel(idx_c));
for m = 1:numel(idx_c)
  parts{m} = sprintf('%d:%d', idx_c(m), pow_c(m));
end
key = strjoin(parts, ',');
end

function [idx_c, pow_c] = canonicalize(idx_in, pow_in)
idx_in = double(idx_in(:));
pow_in = double(pow_in(:));
if numel(idx_in) ~= numel(pow_in)
  error('common_param_groups: index/power length mismatch.');
end
if isempty(idx_in)
  idx_c = zeros(1, 0);
  pow_c = zeros(1, 0);
  return;
end
[idx_sorted, order] = sort(idx_in);
pow_sorted = pow_in(order);
idx_c = zeros(1, 0);
pow_c = zeros(1, 0);
for m = 1:numel(idx_sorted)
  if ~isempty(idx_c) && idx_c(end) == idx_sorted(m)
    pow_c(end) = pow_c(end) + pow_sorted(m);
  else
    idx_c(end + 1) = idx_sorted(m); %#ok<AGROW>
    pow_c(end + 1) = pow_sorted(m); %#ok<AGROW>
  end
end
end

function theta_ens = tie_common_theta_rows(theta_ens, groups)
% Rows in a group are already equal after a shared ETKF update. Averaging
% them removes roundoff without changing that shared ensemble.
for g = 1:numel(groups)
  rows = groups{g}(:);
  if numel(rows) < 2
    continue;
  end
  shared = mean(theta_ens(rows, :), 1);
  theta_ens(rows, :) = repmat(shared, numel(rows), 1);
end
end

%% Console output

function print_common_terms(term_info, min_selection_rate, Nx)
n_adopted = 0;
if ~isempty(term_info)
  n_adopted = nnz([term_info.adopted]);
end
fprintf('Common SINDy: selection rate >= %.3g, adopted %d / %d relative terms.\n', ...
        min_selection_rate, n_adopted, numel(term_info));
fprintf('  %-32s %14s %10s %14s\n', 'Relative term', 'Selected grids', 'Rate', 'Identified coeff');
for k = 1:numel(term_info)
  if ~term_info(k).adopted
    continue;
  end
  label = relative_term_label(term_info(k).offsets, term_info(k).powers, Nx);
  fprintf('  %-32s %8d / %-3d %9.1f%% %+14.6g\n', ...
          label, term_info(k).n_selected, Nx, ...
          100 * term_info(k).selection_rate, term_info(k).coeff_mean);
end
end

function [n_terms, n_shared] = print_common_model(forecast, features, theta_ens, title_text)
% Print the correction at one grid point; common coefficients are shared.
Nx = size(forecast.theta_full_mean, 1);
coeffs = forecast.theta_full_mean;
pe_mask = false(size(coeffs));
spread = zeros(size(coeffs));
if forecast.do_param_est
  pe_mask(forecast.theta_active_idx) = true;
  if ~isempty(theta_ens)
    coeffs(forecast.theta_active_idx) = mean(theta_ens, 2);
    spread(forecast.theta_active_idx) = std(theta_ens, 0, 2);
  end
end
cols = find(coeffs(1,:) ~= 0 | pe_mask(1,:));
n_terms = numel(cols);
n_shared = nnz(pe_mask(1,:));
terms = parse_sindy_features(features, Nx);
fprintf('\n--- %s ---\n', title_text);
fprintf('Equation terms: %d | Shared coefficients estimated by PE: %d | Fixed terms: %d | Grids: %d\n', ...
    n_terms, n_shared, n_terms - n_shared, Nx);
fprintf('  %-32s %13s %13s %8s\n', 'Relative term', 'Coeff. mean', 'Member std', 'Update');
equation = 'r_i =';
for j = cols
  label = relative_term_label(terms(j).indices - 1, terms(j).powers, Nx);
  mode = 'fixed';
  if pe_mask(1,j), mode = 'PE'; end
  fprintf('  %-32s %+13.6g %13.6g %8s\n', label, coeffs(1,j), spread(1,j), mode);
  equation = [equation, sprintf(' %+.6g * (%s)', coeffs(1,j), label)]; %#ok<AGROW>
end
if isempty(cols), equation = [equation, ' 0']; end
fprintf('%s\n', equation);
fprintf('Coefficients above are ensemble means; each member shares its own values across all grids.\n');
end

function label = relative_term_label(offsets, powers, Nx)
% Format a periodic monomial around grid i, e.g. 'x_{i-1} * x_{i+1}'.
offsets = mod(double(offsets) + floor(Nx/2), Nx) - floor(Nx/2);
[offsets, order] = sort(offsets);
powers = powers(order);
parts = cell(1, numel(offsets));
for k = 1:numel(offsets)
  if offsets(k) == 0
    parts{k} = 'x_i';
  else
    parts{k} = sprintf('x_{i%+d}', offsets(k));
  end
  if powers(k) ~= 1
    parts{k} = sprintf('%s^%d', parts{k}, powers(k));
  end
end
if isempty(parts)
  label = '1';
else
  label = strjoin(parts, ' * ');
end
end
