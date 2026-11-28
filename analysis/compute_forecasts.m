clear all; close all;

% COMPUTE_FORECASTS  Compute forecast skill, statistics, and spectral errors.
% Input: results/experiments.
% Output: forecast_skill_{A,B,C}.mat, forecast_statistics_{A,B,C}.mat, spectral_error_C.mat.
% All outputs go to results/analysis. Each forecast is integrated once.
% Forecasts start from the saved truth (perfect initialization; "Baseline" in
% Figs. 7-9) and from each method's analysis mean.

%% Settings and paths
repo_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo_dir, 'core'));
data_dir = fullfile(repo_dir, 'results', 'experiments');
out_dir = fullfile(repo_dir, 'results', 'analysis');
cases = {'A', 'B', 'C'};
file_stems = { ...
  'ens40_sindy0_pe0_ol0_olm999_olw999_pm999_cs999_ey05', ...
  'ens40_sindy1_pe0_ol0_olm999_olw999_pm012_cs020_ey05', ...
  'ens40_sindy1_pe1_ol0_olm999_olw999_pm012_cs020_ey05', ...
  'ens40_sindy1_pe1_ol1_olm001_olw001_pm012_cs020_ey05'};
forecast_days = 30;
start_interval_days = 10;
burnin_days = 300;
truth_version = 6;
late_lead_days = [20 30];
n_pdf_bins = 60;
temporal_max_lag_days = 8;
assert_fidelity_reductions();
base_names = {'Conventional DA', 'SINDy', 'SINDy + PE', 'SINDy + PE + OL'};
configs = {0, 0, 0; 1, 0, 0; 1, 1, 0; 1, 1, 1};
colors = [0 0 0; 0 0.45 0.70; 0.90 0.62 0.00; 0 0.62 0.45; 0.80 0.40 0.55];

for c = 1:numel(cases)
  target_case = cases{c};
  fprintf('Forecasts: Case %s\n', target_case);
  n_run = size(configs, 1);
  runs = repmat(struct('label', '', 'tag', '', 'path', '', 'results', []), n_run, 1);
  inputs = struct('tag', {}, 'path', {}, 'bytes', {}, 'modified', {});
  for k = 1:n_run
    runs(k).tag = file_stems{k};
    runs(k).path = fullfile(data_dir, sprintf('%s_hc%s.mat', file_stems{k}, target_case));
    assert(isfile(runs(k).path), 'Result file not found: %s', runs(k).path);
    runs(k).label = base_names{k};
    fprintf('[%d/%d] Loading %s\n', k, n_run, runs(k).tag);
    S = load(runs(k).path, 'results');
    R = S.results;
    if logical(R.SINDY.use_sindy) ~= logical(configs{k, 1}) ...
        || logical(R.SINDY.use_parameter_estimation) ~= logical(configs{k, 2}) ...
        || logical(R.SINDY.use_outerloop) ~= logical(configs{k, 3})
      error('Loaded %s does not match the requested method.', runs(k).tag);
    end
    if ~strcmpi(char(R.MODEL.hidden_case), target_case)
      error('%s hidden_case is %s, not %s.', runs(k).tag, R.MODEL.hidden_case, target_case);
    end
    runs(k).results = R;
    info = dir(runs(k).path);
    inputs(k).tag = runs(k).tag;
    inputs(k).path = runs(k).path;
    inputs(k).bytes = info.bytes;
    inputs(k).modified = datestr(info.datenum, 'yyyy-mm-dd HH:MM:SS');
  end

  for k = 2:n_run
    if ~isequal(runs(1).results.truth, runs(k).results.truth) ...
        || ~isequal(runs(1).results.time, runs(k).results.time) ...
        || ~isequal(runs(1).results.MODEL, runs(k).results.MODEL) ...
        || ~isequal(runs(1).results.OBS, runs(k).results.OBS)
      error('Saved truth, time, MODEL, or OBS differs between %s and %s.', runs(1).tag, runs(k).tag);
    end
  end

  %% Common forecast starts
  [start_days, snap_ids] = common_forecast_starts( ...
      runs, burnin_days, start_interval_days, forecast_days);
  ref_idx = runs(1).results.forecast_snapshots.truth_idx(snap_ids(1, :));
  for k = 2:n_run
    other = runs(k).results.forecast_snapshots.truth_idx(snap_ids(k, :));
    if any(other ~= ref_idx)
      error('Snapshot truth indices differ across experiments.');
    end
  end
  fprintf('Common starts: %d (%.2f to %.2f days, every %.0f days)\n', ...
          numel(start_days), start_days(1), start_days(end), start_interval_days);

  %% True-model check, then both experiments
  truth_check = check_saved_truth_model( ...
      runs(1).results, snap_ids(1, :), target_case, truth_version);
  fprintf('Truth model check: %s\n', truth_check.message);
  if ~truth_check.passed
    error('Current true model does not reproduce the saved truth: %s', truth_check.message);
  end

  perfect = forecast_curves(runs, snap_ids, forecast_days, ...
      perfect_specs(truth_check.passed), late_lead_days);
  analysis = forecast_curves(runs, snap_ids, forecast_days, ...
      analysis_specs(base_names, truth_check.passed), []);
  check_forecasts(runs, snap_ids, start_days, perfect, analysis, truth_check.passed);


  %% Assemble the analysis results
  fig = struct();
  fig.meta.case = target_case;
  fig.meta.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');
  fig.meta.matlab_version = version;
  fig.meta.sources = inputs;
  fig.meta.definition = [ ...
      'Deterministic RK4 free forecasts, one trajectory per method and start. ', ...
      'Perfect initialization uses saved truth. Analysis initialization uses each ', ...
      'method analysis ensemble mean, not the mean of separately forecast members. ', ...
      'SINDy coefficients are frozen at each start. The true model follows its time-varying ', ...
      'coefficients at valid times. RMSE is spatial RMS at each lead and start, ', ...
      'then an arithmetic mean over the common starts. A nonfinite start makes ', ...
      'the mean at that lead NaN; starts are not dropped.'];
  fig.forecast_days = forecast_days;
  fig.burnin_days = burnin_days;
  fig.start_interval_days = start_interval_days;
  fig.lead_days = perfect.lead_days(:);
  fig.start_days = start_days;
  fig.n_start = numel(start_days);
  fig.snap_ids = snap_ids;
  fig.snap_truth_idx = ref_idx;
  fig.truth_model_check = truth_check;
  fig.panels = struct('title', {}, 'methods', {}, 'mean_rmse', {}, ...
      'line_style', {}, 'color', {}, 'ic_definition', {}, 'rmse', {}, 'diverged', {});
  experiments = {perfect, analysis};
  titles = {'(a) Perfect initialization', '(b) Analysis initialization'};
  initializations = {'All models start from the saved truth.', ...
      ['Each method starts from its own analysis ensemble mean. ', ...
       'Each dashed curve is the true model started from that method''s analysis mean.']};
  for e = 1:2
    E = experiments{e};
    fig.panels(e).title = titles{e};
    fig.panels(e).methods = E.names;
    fig.panels(e).mean_rmse = E.mean_rmse;
    fig.panels(e).line_style = E.line_style;
    fig.panels(e).color = colors(E.color_index, :);
    fig.panels(e).ic_definition = initializations{e};
    fig.panels(e).rmse = E.rmse;
    fig.panels(e).diverged = E.diverged;
    assert(isequaln(mean(E.rmse, 2), reshape(E.mean_rmse, ...
        numel(fig.lead_days), 1, [])), 'Mean RMSE differs from the per-start mean.');
  end

  %% Export both redraw arrays and per-start RMSE for further analysis
  if ~isfolder(out_dir), mkdir(out_dir); end
  mat_path = fullfile(out_dir, sprintf('forecast_skill_%s.mat', target_case));
  save(mat_path, 'fig');
  check = load(mat_path, 'fig');
  assert(isequaln(check.fig, fig), 'MAT round-trip mismatch.');
  fprintf('Saved %s\n', mat_path);
  skill_fig = fig;

  %% Reuse exactly the same truth-initialized forecasts for the other diagnostics
  states = retained_states(runs, snap_ids, start_days, perfect);
  stats_fig = reduce_statistics(states, target_case, inputs, forecast_days, ...
      burnin_days, start_interval_days, late_lead_days, n_pdf_bins, ...
      temporal_max_lag_days, colors(1:4, :), truth_check);
  save_redraw(out_dir, sprintf('forecast_statistics_%s.mat', target_case), stats_fig);
  if strcmp(target_case, 'C')
    spectral_fig = reduce_spectral(states, perfect, skill_fig, stats_fig, runs, ...
        inputs, forecast_days, start_interval_days, burnin_days, late_lead_days);
    save_redraw(out_dir, 'spectral_error_C.mat', spectral_fig);
  end
end


function specs = perfect_specs(include_truth)
  specs = [ ...
      curve_spec('Baseline model', 'truth', 1, 'human', 1, '-', false, 0)
      curve_spec('SINDy', 'truth', 2, 'sindy', 2, '-', false, 0)
      curve_spec('SINDy + PE', 'truth', 3, 'sindy', 3, '-', false, 0)
      curve_spec('SINDy + PE + OL', 'truth', 4, 'sindy', 4, '-', false, 0)];
  if include_truth
    specs(end + 1) = curve_spec( ...
        'True model (Oracle)', 'truth', 1, 'truth', 5, '--', true, 0);
  end
end

function specs = analysis_specs(base_names, include_truth)
  model = {'human', 'sindy', 'sindy', 'sindy'};
  specs = cell(1, 4);
  for k = 1:4
    specs{k} = curve_spec(base_names{k}, 'analysis', k, model{k}, k, '-', false, 0);
  end
  if include_truth
    for k = 1:4
      specs{end + 1} = curve_spec( ...
          sprintf('True model (%s analysis)', base_names{k}), ...
          'analysis', k, 'truth', k, '--', true, k); %#ok<AGROW>
    end
  end
  specs = [specs{:}];
end

function s = curve_spec(name, ic, ic_run, model, color, style, truth_model, pair)
  s = struct( ...
      'name', name, 'ic', ic, 'ic_run', ic_run, 'model', model, ...
      'color', color, 'style', style, 'truth_model', truth_model, 'pair', pair);
end

function exp = forecast_curves(runs, snap_ids, forecast_days, specs, late_range)
  ref = runs(1).results;
  ref_ids = snap_ids(1, :);
  n_start = numel(ref_ids);
  n_method = numel(specs);
  exp.names = {specs.name};
  exp.color_index = [specs.color];
  exp.line_style = {specs.style};
  exp.truth_model = [specs.truth_model];
  exp.pair = [specs.pair];
  exp.ic_run = [specs.ic_run];
  exp.lead_days = [];
  exp.start_days = [];
  exp.rmse = [];
  exp.mean_rmse = [];
  exp.diverged = false(n_start, n_method);
  exp.late_state = [];
  exp.late_truth = [];
  exp.late_leads = [];
  for m = 1:n_method
    if strcmp(specs(m).ic, 'truth')
      x0 = 'truth';
    else
      k = specs(m).ic_run;
      x0 = runs(k).results.forecast_snapshots.xa_mean(:, snap_ids(k, :));
    end
    switch specs(m).model
      case 'human'
        rhs_at = fixed_rhs(ref, '');
      case 'sindy'
        k = specs(m).ic_run;
        rhs_at = sindy_rhs_at(runs(k).results, snap_ids(k, :));
      case 'truth'
        rhs_at = fixed_rhs(ref, char(ref.MODEL.hidden_case));
      otherwise
        error('Unknown forecast model: %s', specs(m).model);
    end
    keep_range = [];
    if ~isempty(late_range) && ~specs(m).truth_model
      keep_range = late_range;
    end
    one = integrate_forecast_rmse( ...
        ref, ref_ids, forecast_days, x0, rhs_at, specs(m).name, keep_range);
    if ~isempty(keep_range)
      exp.late_state(:, :, :, specs(m).ic_run) = one.late_state;
      if isempty(exp.late_truth)
        exp.late_truth = one.late_truth;
        exp.late_leads = one.late_leads;
      else
        assert(isequal(exp.late_truth, one.late_truth), 'Retained truth differs between methods.');
      end
    end
    if isempty(exp.lead_days)
      exp.lead_days = one.lead_days;
      exp.start_days = one.start_days;
      exp.rmse = nan(numel(one.lead_days), n_start, n_method);
      exp.mean_rmse = nan(numel(one.lead_days), n_method);
    elseif any(abs(one.lead_days - exp.lead_days) > 1e-8) ...
        || any(abs(one.start_days - exp.start_days) > 1e-8)
      error('%s lead or start times differ from the other curves.', specs(m).name);
    end
    exp.rmse(:, :, m) = one.rmse;
    exp.mean_rmse(:, m) = one.mean_rmse;
    exp.diverged(:, m) = one.diverged(:);
    fprintf('  diverged %d / %d\n', one.n_diverged, n_start);
  end
end

function rhs_at = fixed_rhs(results, hidden_case)
  F = results.MODEL.mdl_FF;
  if isempty(hidden_case)
    rhs = @(x, t) lorenz96(x, F, t);
  else
    rhs = @(x, t) lorenz96(x, F, t, hidden_case);
  end
  rhs_at = @(i) rhs;
end

function rhs_at = sindy_rhs_at(results, snap_ids)
  fs = results.forecast_snapshots;
  terms = parse_sindy_features(cellstr(fs.feature_names), results.MODEL.mdl_Nx);
  F = results.MODEL.mdl_FF;
  Nx = results.MODEL.mdl_Nx;
  n_feat = numel(terms);
  rhs_at = @at_start;
  function rhs = at_start(i)
    coeffs = full(fs.theta_full{snap_ids(i)});
    if size(coeffs, 1) ~= Nx || size(coeffs, 2) ~= n_feat
      error('theta_full does not match feature_names.');
    end
    rhs = @(x, t) lorenz96(x, F, t, 'X', coeffs, terms);
  end
end

function check = check_saved_truth_model(results, snap_ids, target_case, expected_version)
% Compare one model step with saved truth; non-finite values fail the check.
  MODEL = results.MODEL;
  OBS = results.OBS;
  fs = results.forecast_snapshots;
  check = struct( ...
      'passed', false, ...
      'hidden_case', char(MODEL.hidden_case), ...
      'case_definition_version', NaN, ...
      'expected_version', expected_version, ...
      'tolerance', 1e-6, ...
      'max_abs_error', NaN, ...
      'worst_day', NaN, ...
      'n_checked', 0, ...
      'n_nonfinite', 0, ...
      'nonfinite_fails_check', true, ...
      'message', '');
  if ~isfield(results, 'case_definition_version')
    check.message = 'results.case_definition_version is missing.';
    return;
  end
  check.case_definition_version = results.case_definition_version;
  if ~strcmpi(check.hidden_case, target_case)
    check.message = sprintf('Saved hidden_case %s does not match Case %s.', ...
        check.hidden_case, target_case);
    return;
  end
  if any(~isfinite(fs.truth_idx(snap_ids)))
    check.n_nonfinite = nnz(~isfinite(fs.truth_idx(snap_ids)));
    check.max_abs_error = Inf;
    check.passed = false;
    check.message = ['A snapshot truth index is non-finite, so the truth-model check fails. ', ...
        'Non-finite values are not dropped before the comparison.'];
    return;
  end

  step = round(OBS.obs_freq / MODEL.mdl_dt);
  model_day = 24 * MODEL.mdl_1h;
  day_per_step = MODEL.mdl_dt / model_day;
  probe_days = [0 200 250 400 900 1100 1400];
  probe_fine = round(probe_days / day_per_step) + 1;
  probe_cols = (probe_fine - 1) / step + 1;
  snap_cols = (fs.truth_idx(snap_ids) - 1) / step + 1;
  cols = unique([probe_cols, snap_cols]);
  cols = cols(abs(cols - round(cols)) < 1e-8);
  cols = round(cols);
  cols = cols(cols >= 1 & cols + 1 <= size(results.truth, 2));

  rhs = @(x, t) lorenz96(x, MODEL.mdl_FF, t, MODEL.hidden_case);
  max_err = 0;
  worst_day = NaN;
  n_nonfinite = 0;
  for col = cols
    fine = (col - 1) * step + 1;
    x0 = results.truth(:, col);
    traj = integrate_model_trajectory(rhs, x0, (fine - 1) * MODEL.mdl_dt, MODEL.mdl_dt, step + 1);
    err = finite_max_abs(traj(:, end), results.truth(:, col + 1));
    if ~isfinite(err) || any(~isfinite(x0), 'all')
      n_nonfinite = n_nonfinite + 1;
      err = Inf;
    end
    if err > max_err
      max_err = err;
      worst_day = (fine - 1) * day_per_step;
    end
  end
  check.n_checked = numel(cols);
  check.n_nonfinite = n_nonfinite;
  check.max_abs_error = max_err;
  check.worst_day = worst_day;
  check.passed = ~isempty(cols) && n_nonfinite == 0 && isfinite(max_err) ...
      && max_err <= check.tolerance;
  version_note = '';
  if check.case_definition_version ~= expected_version
    version_note = sprintf(' Saved case_definition_version is %g; current rsindy_experiment writes %g.', ...
        check.case_definition_version, expected_version);
  end
  if check.passed
    check.message = sprintf(['Current lorenz96 case %s reproduces the next saved truth ', ...
        '(max abs %.3g over %d times).%s'], ...
        check.hidden_case, max_err, numel(cols), version_note);
  elseif n_nonfinite > 0
    check.message = sprintf(['Truth-model check failed because %d comparison(s) ', ...
        'contained NaN or Inf. Non-finite values are not ignored by max(abs()).%s'], ...
        n_nonfinite, version_note);
  else
    check.message = sprintf(['Current lorenz96 case %s does not match the next saved truth ', ...
        '(max abs %.3g at day %.2f; tolerance %.1g).%s'], ...
        check.hidden_case, max_err, worst_day, check.tolerance, version_note);
  end
end

function check_forecasts(runs, snap_ids, start_days, perfect, analysis, oracle_on)
  if any(abs(perfect.start_days - start_days) > 1e-8) ...
      || any(abs(analysis.start_days - start_days) > 1e-8)
    error('Forecast start times are not the same in both experiments.');
  end
  if max(abs(perfect.rmse(1, :, :)), [], 'all') > 1e-12
    error('Perfect initialization 0-day RMSE is not zero.');
  end
  for m = find(~analysis.truth_model)
    k = analysis.ic_run(m);
    ids = snap_ids(k, :);
    cycle = runs(k).results.forecast_snapshots.cycle(ids);
    stored = reshape(runs(k).results.rmse_analysis(cycle), 1, []);
    got = reshape(analysis.rmse(1, :, m), 1, []);
    d0 = max(abs(got - stored));
    if d0 > 1e-8
      error('%s 0-day RMSE does not match results.rmse_analysis (max abs %.3g).', ...
          analysis.names{m}, d0);
    end
  end
  for m = find(analysis.truth_model)
    p = analysis.pair(m);
    got = reshape(analysis.rmse(1, :, m), 1, []);
    ref = reshape(analysis.rmse(1, :, p), 1, []);
    d0 = max(abs(got - ref));
    if d0 > 1e-12
      error('%s and %s 0-day RMSE differ by %.3g.', ...
          analysis.names{m}, analysis.names{p}, d0);
    end
  end
  truth_cols = find(perfect.truth_model);
  if oracle_on && ~isempty(truth_cols)
    early = perfect.lead_days <= 2;
    early_rmse = max(perfect.rmse(early, :, truth_cols), [], 'all');
    oracle_rmse = max(perfect.rmse(:, :, truth_cols), [], 'all');
    fprintf('Perfect-init oracle max RMSE %.3g (%.3g within 2 days)\n', ...
        oracle_rmse, early_rmse);
    if early_rmse > 1e-6
      error(['Oracle leaves the saved truth within 2 days (max RMSE %.3g). ', ...
             'Check the case definition, time index, and integrator.'], early_rmse);
    end
  end
  fprintf('Forecast checks passed.\n');
end

function [start_days, snap_ids] = common_forecast_starts(runs, burnin_days, interval_days, forecast_days)
  tol = 1e-6;
  n_run = numel(runs);
  days = cell(n_run, 1);
  max_start = inf;
  for k = 1:n_run
    R = runs(k).results;
    days{k} = R.forecast_snapshots.time(:).' / (24 * R.MODEL.mdl_1h);
    max_start = min(max_start, R.time(end) / (24 * R.MODEL.mdl_1h) - forecast_days);
  end
  origin = days{1};
  passed = find(origin >= burnin_days);
  if isempty(passed)
    error('No snapshot at or after day %g.', burnin_days);
  end
  anchor = NaN;
  for ii = 1:numel(passed)
    day = origin(passed(ii));
    if day > max_start
      break;
    end
    shared = true;
    for k = 2:n_run
      if nnz(abs(days{k} - day) <= tol) ~= 1
        shared = false;
        break;
      end
    end
    if shared
      anchor = day;
      break;
    end
  end
  if ~isfinite(anchor)
    error('No snapshot at or after day %g is shared by all experiments.', burnin_days);
  end
  n_start = floor((max_start - anchor) / interval_days + 1e-9) + 1;
  if n_start < 1
    error('First common snapshot (day %.4f) does not leave %g days of truth.', ...
          anchor, forecast_days);
  end
  start_days = anchor + (0:n_start-1) * interval_days;
  snap_ids = zeros(n_run, n_start);
  for s = 1:n_start
    for k = 1:n_run
      gap = abs(days{k} - start_days(s));
      hit = find(gap <= tol);
      if numel(hit) ~= 1
        [nearest_gap, nearest] = min(gap);
        error(['No saved snapshot at day %.6f in %s (nearest %.6f, %.3g days away). ' ...
               'Not substituting a nearby time.'], ...
              start_days(s), runs(k).label, days{k}(nearest), nearest_gap);
      end
      if ~snapshot_covers(runs(k).results, hit, forecast_days)
        error('Snapshot at day %.6f in %s does not cover %g forecast days.', ...
              start_days(s), runs(k).label, forecast_days);
      end
      snap_ids(k, s) = hit;
    end
  end
end

function ok = snapshot_covers(results, snap_index, forecast_days)
  MODEL = results.MODEL;
  OBS = results.OBS;
  fs = results.forecast_snapshots;
  step = round(OBS.obs_freq / MODEL.mdl_dt);
  n_fine = round(forecast_days * 24 * MODEL.mdl_1h / MODEL.mdl_dt);
  t0 = fs.truth_idx(snap_index);
  ok = t0 == round(t0) && mod(t0 - 1, step) == 0 && mod(n_fine, step) == 0 ...
      && (t0 - 1) / step + 1 + n_fine / step <= size(results.truth, 2);
end

function out = integrate_forecast_rmse(truth_results, snap_ids, forecast_days, x0, rhs_at, label, late_range)
% Free-forecast RMSE at saved truth times.
% x0 is Nx x nStart, or 'truth' to start from the saved truth.
% rhs_at(i) is the model used for start i, held fixed during the forecast.
% RMSE is over state variables. The mean is over starts, and is missing
% at any lead where a start is non-finite.

if nargin < 6 || isempty(label)
  label = '';
end
MODEL = truth_results.MODEL;
OBS   = truth_results.OBS;
fs    = truth_results.forecast_snapshots;
if numel(truth_results.time) ~= size(truth_results.truth, 2)
  error('results.time and results.truth have different lengths.');
end

Nx = MODEL.mdl_Nx;
model_day = 24 * MODEL.mdl_1h;
step_per_cycle = round(OBS.obs_freq / MODEL.mdl_dt);
if abs(step_per_cycle * MODEL.mdl_dt - OBS.obs_freq) > 1e-12
  error('OBS.obs_freq is not an integer number of MODEL.mdl_dt.');
end
n_fine = round(forecast_days * model_day / MODEL.mdl_dt);
if abs(n_fine * MODEL.mdl_dt - forecast_days * model_day) > 1e-8
  error('forecast_days does not land on a model time step.');
end
if mod(n_fine, step_per_cycle) ~= 0
  error('Forecast end does not land on a saved truth time.');
end

% truth_idx is the fine-model index. results.truth keeps
% columns (0:N_da-1)*step_per_cycle + 1.
n_cycles = n_fine / step_per_cycle;
eval_step = 1:step_per_cycle:(n_fine + 1);
lead_days = ((eval_step - 1) * MODEL.mdl_dt / model_day).';
use_truth_ic = ischar(x0) && strcmp(x0, 'truth');
n_start = numel(snap_ids);
if ~use_truth_ic && ~isequal(size(x0), [Nx, n_start])
  error('x0 must be %d x %d or ''truth''.', Nx, n_start);
end

if ~isempty(label)
  fprintf('%s\n', label);
end
rmse = nan(numel(lead_days), n_start);
start_days = zeros(1, n_start);
n_truth = size(truth_results.truth, 2);
late_idx = [];
if ~isempty(late_range)
  [late_idx, out.late_leads] = late_lead_index(lead_days, late_range);
  out.late_state = nan(Nx, numel(late_idx), n_start);
  out.late_truth = nan(Nx, numel(late_idx), n_start);
end
for i = 1:n_start
  k = snap_ids(i);
  t0 = fs.truth_idx(k);
  if t0 ~= round(t0) || mod(t0 - 1, step_per_cycle) ~= 0
    error('Snapshot cycle %g: truth_idx is not on the saved truth grid.', fs.cycle(k));
  end
  col0 = (t0 - 1) / step_per_cycle + 1;
  col1 = col0 + n_cycles;
  if col1 > n_truth
    error('Snapshot cycle %g: truth does not cover the %g-day forecast.', ...
          fs.cycle(k), forecast_days);
  end
  if abs(truth_results.time(col0) - fs.time(k)) > 1e-8 ...
      || abs(truth_results.time(col1) - (fs.time(k) + forecast_days * model_day)) > 1e-8
    error('Snapshot cycle %g: truth time does not match the snapshot time.', fs.cycle(k));
  end

  truth_win = truth_results.truth(:, col0:col1);
  if any(~isfinite(truth_win), 'all')
    error('Truth is non-finite in the forecast starting at cycle %g.', fs.cycle(k));
  end
  if use_truth_ic
    x_init = truth_win(:, 1);
  else
    x_init = x0(:, i);
  end
  start_days(i) = fs.time(k) / model_day;

  traj = integrate_model_trajectory( ...
      rhs_at(i), x_init, (t0 - 1) * MODEL.mdl_dt, MODEL.mdl_dt, n_fine + 1);
  state = traj(:, eval_step);
  if ~isempty(late_idx)
    out.late_state(:, :, i) = state(:, late_idx);
    out.late_truth(:, :, i) = truth_win(:, late_idx);
  end
  valid = all(isfinite(state), 1);
  if any(valid)
    err = state(:, valid) - truth_win(:, valid);
    rmse(valid(:), i) = sqrt(mean(err.^2, 1)).';
  end
  if ~valid(1)
    fprintf('  Diverged at the initial state, day %.2f\n', start_days(i));
  elseif ~all(valid)
    first_bad = find(~valid, 1);
    fprintf('  Diverged: start day %.2f, lead %.3f day\n', ...
            start_days(i), lead_days(first_bad));
  elseif abs(rmse(1, i) - sqrt(mean((x_init - truth_win(:, 1)).^2))) > 1e-12
    error('0-day RMSE does not match the initial state at cycle %g.', fs.cycle(k));
  end
  if i == 1 || i == n_start || mod(i, max(1, floor(n_start / 10))) == 0
    fprintf('  %d / %d (day %.2f)\n', i, n_start, start_days(i));
  end
end

diverged = ~all(isfinite(rmse), 1);
all_finite = all(isfinite(rmse), 2);
mean_rmse = nan(numel(lead_days), 1);
mean_rmse(all_finite) = mean(rmse(all_finite, :), 2);

out.lead_days  = lead_days;
out.start_days = start_days;
out.rmse       = rmse;
out.mean_rmse  = mean_rmse;
out.diverged   = diverged;
out.n_diverged = sum(diverged);
end

function states = retained_states(runs, snap_ids, start_days, perfect)
  n_method = numel(runs);
  assert(isequal(perfect.ic_run(1:n_method), 1:n_method) && ~any(perfect.truth_model(1:n_method)), ...
      'Retained states are not the experiment models in run order.');
  states.truth_state = perfect.late_truth;
  states.method_state = perfect.late_state;
  states.lead_days = perfect.late_leads;
  states.start_days = start_days;
  states.absolute_days = states.lead_days + start_days;
  states.overlap = overlap_record(states.absolute_days);
  labels = {runs.label};
  states.methods = struct('label', labels);
  states.nonfinite = nonfinite_record(states.truth_state, states.method_state, labels);
  cycles = zeros(n_method, numel(start_days));
  truth_idx = cycles;
  zero_day = 0;
  for k = 1:n_method
    fs = runs(k).results.forecast_snapshots;
    cycles(k, :) = fs.cycle(snap_ids(k, :));
    truth_idx(k, :) = fs.truth_idx(snap_ids(k, :));
    zero_day = max(zero_day, max(abs(perfect.rmse(1, :, k))));
    assert(max(abs(fs.time(snap_ids(k, :))/(24*runs(k).results.MODEL.mdl_1h)-start_days)) < 1e-8, ...
        'Retained-state snapshot time mismatch.');
  end
  assert(all(cycles == cycles(1, :), 'all') && all(truth_idx == truth_idx(1, :), 'all'), ...
      'Retained-state starts differ between methods.');
  assert(zero_day == 0, 'Truth-initialized 0-day RMSE is not zero (max %.3g).', zero_day);
  states.truth_init_zero_day_rmse_max = zero_day;
  states.starts = struct('day', start_days, 'snap_ids', snap_ids, 'cycle', cycles, ...
      'truth_idx', truth_idx(1, :), 't_start', runs(1).results.forecast_snapshots.time(snap_ids(1, :)));
end

function save_redraw(out_dir, name, fig)
  if ~isfolder(out_dir), mkdir(out_dir); end
  path = fullfile(out_dir, name);
  save(path, 'fig');
  loaded = load(path, 'fig');
  assert(isequaln(loaded.fig, fig), 'MAT round-trip mismatch: %s', name);
  fprintf('Saved %s\n', path);
end

function fig = reduce_statistics(states, target_case, inputs, forecast_days, ...
    burnin_days, start_interval_days, late_lead_days, n_pdf_bins, temporal_max_lag_days, colors, truth_check)
  truth = states.truth_state;
  method = states.method_state;
  lead_days = states.lead_days;
  start_days = states.start_days;
  truth_color = [0.35 0.35 0.35];
  %% Reduce states to PDF, moments, and spatial/temporal correlations
  values = cell(1, 1 + numel(states.methods));
  names = cell(1, numel(values));
  styles = cell(1, numel(values));
  series_colors = zeros(numel(values), 3);
  values{1} = truth;
  names{1} = 'Saved truth';
  styles{1} = '--';
  series_colors(1, :) = truth_color;
  for k = 1:numel(states.methods)
    values{k + 1} = method(:, :, :, k);
    names{k + 1} = states.methods(k).label;
    styles{k + 1} = '-';
    series_colors(k + 1, :) = colors(k, :);
  end

  finite_pool = [];
  for i = 1:numel(values)
    sample = values{i}(:);
    finite_pool = [finite_pool; sample(isfinite(sample))]; %#ok<AGROW>
  end
  edges = common_bin_edges(finite_pool, n_pdf_bins);
  series = repmat(empty_series(), 1, numel(values));
  for i = 1:numel(values)
    series(i) = series_statistics(values{i}, names{i}, lead_days, ...
        n_pdf_bins, temporal_max_lag_days);
    series(i).line_style = styles{i};
    series(i).color = series_colors(i, :);
    if series(i).valid
      series(i).pdf = histogram_density(values{i}(:), edges);
      series(i).pdf_integral = sum(series(i).pdf .* diff(edges));
      if abs(series(i).pdf_integral - 1) > 1e-8
        error('%s PDF integral is %.6g, not 1.', names{i}, series(i).pdf_integral);
      end
      if isfinite(series(i).C0) && series(i).C0 > 0
        if abs(series(i).rho(1) - 1) > 1e-8
          error('%s lag-0 autocorrelation is not 1.', names{i});
        end
        if series(i).symmetry_max_abs > 1e-8
          error('%s violates C(lag) = C(Nx-lag).', names{i});
        end
        if abs(series(i).temporal_C0 - series(i).C0) > 1e-8
          error('%s temporal C(0) does not match spatial C(0).', names{i});
        end
        if abs(series(i).temporal_rho(1) - 1) > 1e-8
          error('%s temporal lag 0 is not 1.', names{i});
        end
      elseif any(isfinite(series(i).rho)) || any(isfinite(series(i).temporal_rho))
        error('%s autocorrelation should be undefined.', names{i});
      end
      [Nx, Nt, Ns] = size(values{i});
      expected_pairs = Ns * Nx * (Nt - (0:numel(series(i).temporal_lag_days) - 1).');
      if ~isequal(series(i).temporal_pair_count, expected_pairs)
        error('%s temporal pair counts do not follow Nt-k.', names{i});
      end
    else
      series(i).pdf = nan(1, numel(edges) - 1);
      series(i).pdf_integral = NaN;
    end
  end


  %% Assemble the figure data
  fig = struct();
  fig.meta.case = target_case;
  fig.meta.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');
  fig.meta.matlab_version = version;
  fig.meta.sources = inputs;
  fig.meta.forecast = [ ...
      'One deterministic forecast per method and start, initialized from the saved truth ', ...
      '(nature run) at the start, with SINDy coefficients fixed at the start. Not a forecast ensemble mean.'];
  fig.definition = fidelity_definition();
  fig.forecast_days = forecast_days;
  fig.burnin_days = burnin_days;
  fig.start_interval_days = start_interval_days;
  fig.late_lead_days = late_lead_days;
  fig.lead_days = lead_days;
  fig.start_days = start_days;
  fig.n_start = numel(start_days);
  fig.absolute_day_min = min(states.absolute_days, [], 'all');
  fig.absolute_day_max = max(states.absolute_days, [], 'all');
  fig.overlap = states.overlap;
  fig.n_duplicate_slots = states.overlap.n_duplicate_slots;
  fig.starts = states.starts;
  fig.bin_edges = edges;
  fig.bin_centers = (edges(1:end-1) + edges(2:end)) / 2;
  fig.bin_widths = diff(edges);
  fig.lags = series(1).lags;
  fig.temporal_lag_days = series(1).temporal_lag_days;
  fig.temporal_max_lag_days = temporal_max_lag_days;
  fig.series = series;
  for i = 1:numel(fig.series)
    fig.series(i).temporal_defined = isempty(fig.series(i).temporal_reason) ...
        && all(isfinite(fig.series(i).temporal_rho));
    fprintf('  %s: mean %.6f, STD %.6f, nonfinite %d\n', ...
        fig.series(i).name, fig.series(i).mean, fig.series(i).std, fig.series(i).n_nonfinite);
  end
  fig.checks.truth_model = truth_check;
  fig.checks.truth_init_zero_day_rmse_max = states.truth_init_zero_day_rmse_max;
  fig.checks.nonfinite = states.nonfinite;
  fig.note = 'Late-forecast statistics pooled across starts and regimes; not an invariant measure.';

end

function assert_fidelity_reductions()
% Synthetic checks for the PDF, circular correlation, and period rule.
  edges = [1, 2.5, 4];
  pdf = histogram_density((1:4).', edges);
  widths = diff(edges);
  if abs(sum(pdf .* widths) - 1) > 1e-12
    error('Synthetic PDF does not integrate to 1.');
  end

  state = reshape(1:8, 4, 1, 2);
  detail = spatial_autocorrelation(state);
  if abs(detail.C_all(1) - 5.25) > 1e-12 || abs(detail.C(2) - 3.75) > 1e-12
    error('Synthetic spatial autocorrelation does not match the pooled-mean definition.');
  end
  if abs(detail.rho(1) - 1) > 1e-12 || detail.symmetry_max_abs > 1e-10
    error('Lag-0 autocorrelation is not 1, or the periodic symmetry failed.');
  end
  shifted = state;
  for s = 1:2
    shifted(:, 1, s) = circshift(state(:, 1, s), 2);
  end
  shifted_detail = spatial_autocorrelation(shifted);
  if max(abs(shifted_detail.rho - detail.rho)) > 1e-12
    error('A periodic shift changed the spatial autocorrelation.');
  end
  flat = state(:);
  mu = mean(flat);
  wrong = mean((flat - mu) .* (circshift(flat, -1) - mu));
  if abs(detail.C(2) - wrong) < 1e-6
    error('Autocorrelation crossed a time or start boundary.');
  end
  reference = reference_circular_correlation(state, mu);
  if max(abs(reference - detail.C_all)) > 1e-12
    error('Vectorized autocorrelation disagrees with the index loop.');
  end

  constant = ones(4, 2, 3);
  constant_detail = spatial_autocorrelation(constant);
  if any(isfinite(constant_detail.rho)) || ~strcmp(constant_detail.reason, 'C0_not_positive')
    error('A constant series must leave the autocorrelation undefined.');
  end
  constant_pdf = histogram_density(constant(:), constant_edges(constant(:)));
  if abs(sum(constant_pdf .* diff(constant_edges(constant(:)))) - 1) > 1e-12
    error('PDF of a constant series does not integrate to 1.');
  end

  clean = reshape(1:60, 5, 3, 4);
  dirty = clean;
  dirty(1, 1, 1) = NaN;
  clean_stat = series_statistics(clean, 'clean', (0:2).', 8, 1);
  dirty_stat = series_statistics(dirty, 'dirty', (0:2).', 8, 1);
  if ~clean_stat.valid || dirty_stat.valid || dirty_stat.n_nonfinite ~= 1 ...
      || any(isfinite(dirty_stat.pdf)) || any(isfinite(dirty_stat.rho)) ...
      || any(isfinite(dirty_stat.temporal_rho)) || any(isfinite(dirty_stat.temporal_covariance)) ...
      || isfinite(dirty_stat.mean) || isfinite(dirty_stat.std)
    error('A non-finite sample must invalidate that series only.');
  end
  assert_temporal_reductions();

  if isfinite(finite_max_abs([0, nan], [0, 0])) ...
      || isfinite(finite_max_abs([0, inf], [0, 1]))
    error('Maximum absolute error hid a non-finite value.');
  end
  if finite_max_abs([1, -2], [1, 1]) ~= 3
    error('finite_max_abs returned the wrong finite error.');
  end

  starts = [0, 10, 20, 30];
  if ~isequal(contained_start_index(starts, 30, [0, 60]), [1, 2, 3])
    error('A forecast that ends exactly on interval_end must be excluded.');
  end
  if ~isequal(contained_start_index(starts, 30, [10, 50]), 2)
    error('Period extraction did not keep only fully contained windows.');
  end
  if ~isempty(contained_start_index(0, 30, [0, 30]))
    error('A window that touches the end of a half-open interval was kept.');
  end
  if ~isequal(contained_start_index(starts, 30, []), 1:4)
    error('An empty period interval must keep every start.');
  end

  probe_days = [0, 0; 360, 0.15; 900, 0.15; 1350, 0; 1825, 0];
  probe_third = [0, 0; 360, 0; 900, 0.10; 1350, 0.10; 1825, 0.10];
  for i = 1:size(probe_days, 1)
    [w2, w3] = probe_case_c(probe_days(i, 1) * 0.2, 8);
    if abs(w2 - probe_days(i, 2)) > 1e-10 || abs(w3 - probe_third(i, 2)) > 1e-10
      error('Case C probe does not match lorenz96.m at day %g.', probe_days(i, 1));
    end
  end
end

function assert_temporal_reductions()
% The temporal sum stays inside one grid point and one forecast start.
  lead_days = (0:3).';
  state = zeros(1, 4, 1);
  state(1, :, 1) = [1, 2, 3, 10];
  detail = temporal_autocorrelation(state, lead_days, 1);
  reference = reference_temporal_correlation(state, detail.mu, 1);
  if max(abs(detail.C - reference.C)) > 1e-12
    error('Temporal autocorrelation disagrees with the index loop.');
  end
  if abs(detail.rho(1) - 1) > 1e-12
    error('Temporal lag-0 autocorrelation is not 1.');
  end
  spatial = spatial_autocorrelation(state);
  if abs(detail.C0 - spatial.C0) > 1e-12
    error('Temporal C(0) does not match spatial C(0).');
  end
  if ~isequal(detail.pair_count, [4; 3])
    error('Temporal pair counts are not Nx*Ns*(Nt-k).');
  end
  mu = detail.mu;
  segment = state(1, :, 1) - mu;
  circular = mean(segment .* circshift(segment, -1, 2));
  if abs(detail.C(2) - circular) < 1e-8
    error('Temporal autocorrelation used a periodic time boundary.');
  end

  split_state = zeros(1, 3, 2);
  split_state(1, :, 1) = [1, 2, 3];
  split_state(1, :, 2) = [100, 101, 102];
  split_detail = temporal_autocorrelation(split_state, (0:2).', 1);
  flat = split_state(:);
  wrong = mean((flat(1:end-1) - mean(flat)) .* (flat(2:end) - mean(flat)));
  if abs(split_detail.C(2) - wrong) < 1e-6
    error('Temporal autocorrelation crossed a forecast-start boundary.');
  end

  constant = temporal_autocorrelation(ones(2, 4, 2), (0:3).' * 0.05, 0.1);
  if any(isfinite(constant.rho)) || ~strcmp(constant.reason, 'C0_not_positive')
    error('A constant series must leave the temporal autocorrelation undefined.');
  end
  missing = ones(2, 4, 2);
  missing(1, 1, 1) = Inf;
  missing_detail = temporal_autocorrelation(missing, (0:3).' * 0.05, 0.1);
  if any(isfinite(missing_detail.rho)) || ~strcmp(missing_detail.reason, 'nonfinite')
    error('A non-finite series must invalidate the whole temporal autocorrelation.');
  end

  wide = zeros(1, 3, 1);
  wide(1, :, 1) = [1, 0, -1];
  wide_detail = temporal_autocorrelation(wide, (0:2).', 2);
  if abs(wide_detail.rho(1) - 1) > 1e-12 || abs(wide_detail.rho(3) + 1.5) > 1e-12
    error('The unclipped temporal estimator did not reproduce rho = [1, value, -1.5].');
  end
  if abs(wide_detail.rho(3)) <= 1
    error('The test no longer exercises |rho| greater than 1.');
  end

  rejected = false;
  try
    temporal_autocorrelation(reshape(1:8, 2, 4, 1), (0:3).' * 0.05, 0.03);
  catch
    rejected = true;
  end
  if ~rejected
    error('A maximum lag that misses the time step was accepted.');
  end
  rejected = false;
  try
    temporal_autocorrelation(reshape(1:6, 1, 3, 2), (0:2).', 3);
  catch
    rejected = true;
  end
  if ~rejected
    error('A maximum lag outside the saved window was accepted.');
  end
end

function reference = reference_temporal_correlation(state, mu, max_step)
  [Nx, Nt, Ns] = size(state);
  reference = struct('C', zeros(max_step + 1, 1), 'pair_count', zeros(max_step + 1, 1));
  for k = 0:max_step
    acc = 0;
    for s = 1:Ns
      for i = 1:Nx
        for n = 1:(Nt - k)
          acc = acc + (state(i, n, s) - mu) * (state(i, n + k, s) - mu);
        end
      end
    end
    reference.pair_count(k + 1) = Ns * Nx * (Nt - k);
    reference.C(k + 1) = acc / reference.pair_count(k + 1);
  end
end

function record = nonfinite_record(truth_state, method_state, method_names)
  n_start = size(truth_state, 3);
  n_method = size(method_state, 4);
  record.truth_count_by_start = reshape(sum(sum(~isfinite(truth_state), 1), 2), 1, n_start);
  record.method_count_by_start = zeros(n_method, n_start);
  for k = 1:n_method
    record.method_count_by_start(k, :) = reshape( ...
        sum(sum(~isfinite(method_state(:, :, :, k)), 1), 2), 1, n_start);
  end
  record.truth_n_nonfinite = sum(record.truth_count_by_start);
  record.method_n_nonfinite = sum(record.method_count_by_start, 2).';
  record.method_names = method_names;
end

function stat = series_statistics(state, name, lead_days, n_bins, max_lag_days)
  stat = empty_series();
  stat.name = name;
  stat.n_samples = numel(state);
  stat.n_nonfinite = nnz(~isfinite(state));
  stat.n_finite = stat.n_samples - stat.n_nonfinite;
  [Nx, Nt, Ns] = size(state);
  stat.nonfinite_count_by_start = reshape(sum(sum(~isfinite(state), 1), 2), 1, Ns);
  stat.start_has_nonfinite = stat.nonfinite_count_by_start > 0;
  stat.n_starts_nonfinite = nnz(stat.start_has_nonfinite);
  stat.lags = (0:floor(Nx / 2)).';
  stat.lead_days = lead_days(:);
  grid = temporal_lag_grid(lead_days, max_lag_days, Nt);
  stat.temporal_lag_days = grid.lag_days;
  stat.temporal_pair_count = Ns * Nx * (Nt - grid.lag_steps);
  if stat.n_nonfinite > 0
    stat.valid = false;
    stat.reason = sprintf('%d non-finite values; finite values were not used.', stat.n_nonfinite);
    stat.temporal_reason = 'nonfinite';
    stat.mean = NaN;
    stat.std = NaN;
    stat.rho = nan(numel(stat.lags), 1);
    stat.C = nan(numel(stat.lags), 1);
    stat.C0 = NaN;
    stat.pdf = nan(1, n_bins);
    stat.temporal_covariance = nan(numel(grid.lag_days), 1);
    stat.temporal_rho = nan(numel(grid.lag_days), 1);
    stat.temporal_C0 = NaN;
    return;
  end
  detail = spatial_autocorrelation(state);
  temporal = temporal_autocorrelation(state, lead_days, max_lag_days);
  stat.valid = true;
  stat.autocorr_reason = detail.reason;
  stat.mean = detail.mu;
  stat.std = std(state(:), 1);
  stat.rho = detail.rho;
  stat.C = detail.C;
  stat.C0 = detail.C0;
  stat.symmetry_max_abs = detail.symmetry_max_abs;
  stat.temporal_covariance = temporal.C;
  stat.temporal_rho = temporal.rho;
  stat.temporal_C0 = temporal.C0;
  stat.temporal_reason = temporal.reason;
  stat.temporal_pair_count = temporal.pair_count;
  if isfinite(stat.C0) && isfinite(stat.temporal_C0) ...
      && abs(stat.C0 - stat.temporal_C0) > 1e-8 * max(1, abs(stat.C0))
    error('%s temporal C(0) differs from spatial C(0).', name);
  end
end

function s = empty_series()
  s = struct( ...
      'name', '', 'valid', false, 'reason', '', ...
      'mean', NaN, 'std', NaN, 'n_samples', 0, 'n_finite', 0, 'n_nonfinite', 0, ...
      'n_starts_nonfinite', 0, 'nonfinite_count_by_start', [], 'start_has_nonfinite', [], ...
      'pdf', [], 'pdf_integral', NaN, 'rho', [], 'C', [], 'C0', NaN, 'lags', [], ...
      'symmetry_max_abs', NaN, 'autocorr_reason', '', 'lead_days', [], ...
      'temporal_lag_days', [], 'temporal_covariance', [], 'temporal_rho', [], ...
      'temporal_pair_count', [], 'temporal_C0', NaN, 'temporal_reason', '', ...
      'line_style', '-', 'color', [0 0 0]);
end

function detail = spatial_autocorrelation(state)
% C(lag) averages (x_i - mu)(x_{i+lag} - mu) over state, lead, and start.
% mu is the mean of that same pool. Each product uses one time and one start.
  [Nx, ~, n_start] = size(state);
  detail = struct('mu', NaN, 'C', [], 'C_all', [], 'C0', NaN, ...
      'rho', [], 'lags', (0:floor(Nx / 2)).', 'symmetry_max_abs', NaN, 'reason', '');
  if any(~isfinite(state), 'all')
    detail.reason = 'nonfinite';
    detail.rho = nan(numel(detail.lags), 1);
    detail.C = detail.rho;
    return;
  end
  mu = mean(state(:));
  samples = reshape(state, Nx, []);
  centered = samples - mu;
  C_all = zeros(Nx, 1);
  n_values = numel(state);
  for lag = 0:Nx - 1
    shifted = circshift(centered, -lag, 1);
    C_all(lag + 1) = sum(centered(:) .* shifted(:)) / n_values;
  end
  detail.mu = mu;
  detail.C_all = C_all;
  detail.C0 = C_all(1);
  detail.C = C_all(1:numel(detail.lags));
  lag_index = (0:Nx - 1).';
  mirror = C_all(mod(Nx - lag_index, Nx) + 1);
  detail.symmetry_max_abs = max(abs(C_all - mirror));
  if ~(isfinite(detail.C0) && detail.C0 > 0)
    detail.reason = 'C0_not_positive';
    detail.rho = nan(numel(detail.lags), 1);
    return;
  end
  detail.rho = detail.C / detail.C0;
  if n_start < 1
    detail.reason = 'no_starts';
  end
end

function detail = temporal_autocorrelation(state, lead_days, max_lag_days)
% C(k) averages (x(i,n)-mu)(x(i,n+k)-mu) inside one grid point and one start.
% The denominator at lag k is Nx*Ns*(Nt-k). Time is not treated as periodic.
  [Nx, Nt, Ns] = size(state);
  grid = temporal_lag_grid(lead_days, max_lag_days, Nt);
  n_lag = numel(grid.lag_days);
  detail = struct('mu', NaN, 'C', nan(n_lag, 1), 'rho', nan(n_lag, 1), 'C0', NaN, ...
      'lag_days', grid.lag_days, 'pair_count', Ns * Nx * (Nt - grid.lag_steps), 'reason', '');
  if any(~isfinite(state), 'all')
    detail.reason = 'nonfinite';
    return;
  end
  mu = mean(state(:));
  centered = state - mu;
  C = zeros(n_lag, 1);
  for k = grid.lag_steps.'
    left = centered(:, 1:(Nt - k), :);
    right = centered(:, (1 + k):Nt, :);
    C(k + 1) = sum(left(:) .* right(:)) / detail.pair_count(k + 1);
  end
  detail.mu = mu;
  detail.C = C;
  detail.C0 = C(1);
  if ~(isfinite(detail.C0) && detail.C0 > 0)
    detail.reason = 'C0_not_positive';
    return;
  end
  detail.rho = C / detail.C0;
end

function grid = temporal_lag_grid(lead_days, max_lag_days, n_time)
  lead_days = lead_days(:);
  if numel(lead_days) ~= n_time
    error('Lead-time vector length does not match the state array.');
  end
  if n_time < 2
    error('Temporal autocorrelation needs at least two equally spaced lead times.');
  end
  spacing = diff(lead_days);
  if any(~isfinite(spacing)) || max(abs(spacing - spacing(1))) > 1e-8 || spacing(1) <= 0
    error(['Selected lead times are not equally spaced. ', ...
        'Check late_lead_days and the saved truth cadence.']);
  end
  dt = spacing(1);
  if ~(isscalar(max_lag_days) && isfinite(max_lag_days) && max_lag_days >= 0)
    error('temporal_max_lag_days must be a finite, non-negative number of days.');
  end
  n_lag = round(max_lag_days / dt);
  if abs(n_lag * dt - max_lag_days) > 1e-8
    error('temporal_max_lag_days (%g) is not a multiple of the lead spacing (%g days).', ...
        max_lag_days, dt);
  end
  if n_lag >= n_time
    error('Maximum lag %g days does not fit in the %d selected lead times.', ...
        max_lag_days, n_time);
  end
  grid.dt = dt;
  grid.lag_steps = (0:n_lag).';
  grid.lag_days = grid.lag_steps * dt;
end

function C_all = reference_circular_correlation(state, mu)
  [Nx, n_lead, n_start] = size(state);
  C_all = zeros(Nx, 1);
  for lag = 0:Nx - 1
    acc = 0;
    for s = 1:n_start
      for t = 1:n_lead
        x = state(:, t, s);
        for i = 1:Nx
          j = mod(i - 1 + lag, Nx) + 1;
          acc = acc + (x(i) - mu) * (x(j) - mu);
        end
      end
    end
    C_all(lag + 1) = acc / numel(state);
  end
end

function pdf = histogram_density(values, edges)
  values = values(:);
  if any(~isfinite(values))
    error('histogram_density received a non-finite value.');
  end
  counts = histcounts(values, edges);
  widths = diff(edges);
  pdf = counts ./ (numel(values) * widths);
  if abs(sum(pdf .* widths) - 1) > 1e-8
    error('Histogram density does not integrate to 1.');
  end
end

function edges = common_bin_edges(finite_values, n_bins)
  finite_values = finite_values(isfinite(finite_values));
  if isempty(finite_values)
    edges = linspace(0, 1, n_bins + 1);
    return;
  end
  lo = min(finite_values);
  hi = max(finite_values);
  if hi > lo
    edges = linspace(lo, hi, n_bins + 1);
  else
    edges = lo + ((0:n_bins) - n_bins / 2);
  end
end

function edges = constant_edges(values)
  edges = common_bin_edges(values(:), 4);
end

function idx = contained_start_index(start_days, forecast_days, interval)
% Always a row, so lead (column) + start (row) stays a matrix.
  start_days = start_days(:).';
  if isempty(interval)
    idx = 1:numel(start_days);
    return;
  end
  idx = find(start_days >= interval(1) & (start_days + forecast_days) < interval(2));
  idx = reshape(idx, 1, []);
end

function inside = window_inside(lead_days, late_range)
  lead_days = lead_days(:);
  inside = numel(late_range) == 2 && late_range(2) >= late_range(1) ...
      && min(abs(lead_days - late_range(1))) <= 1e-8 ...
      && min(abs(lead_days - late_range(2))) <= 1e-8;
end

function err = finite_max_abs(a, b)
  if any(~isfinite(a), 'all') || any(~isfinite(b), 'all')
    err = Inf;
    return;
  end
  difference = a - b;
  if any(~isfinite(difference), 'all')
    err = Inf;
    return;
  end
  if isempty(difference)
    err = Inf;
    return;
  end
  err = max(abs(difference), [], 'all');
  if ~isfinite(err)
    err = Inf;
  end
end

function overlap = overlap_record(absolute_days)
  keys = round(absolute_days(:) / 1e-6);
  n_slots = numel(keys);
  n_unique = numel(unique(keys));
  overlap = struct( ...
      'policy', 'retain_per_start', ...
      'description', ['Shared absolute times stay in the sample once per start. ', ...
        'Truth uses the same weights. Duplicates are not removed.'], ...
      'n_slots', n_slots, ...
      'n_unique_absolute_times', n_unique, ...
      'n_duplicate_slots', n_slots - n_unique);
end

function text = fidelity_definition()
  text = struct();
  text.position = ['Late-forecast statistical fidelity at leads 20-30 days. ', ...
      'Not an invariant measure, and not evidence that the initial state has been forgotten.'];
  text.pdf = ['Pool state values over variables, selected leads, and starts. ', ...
      'One set of bin edges covers every finite value. The curve connects histogram densities. ', ...
      'A series with any non-finite value is omitted rather than reduced to its finite values.'];
  text.autocorrelation = ['mu is the mean of the pooled state values of that series. ', ...
      'C(lag) = mean of (x_i - mu)(x_{i+lag mod Nx} - mu) over state, lead, and start. ', ...
      'rho(lag) = C(lag) / C(0). Products are taken inside one time and one start. ', ...
      'This is not the autocorrelation after removing each snapshot''s spatial mean. ', ...
      'A single mu lets differences between regimes enter C. If C(0) is not positive, rho is NaN.'];
  text.temporal = ['mu is that same pooled mean. ', ...
      'C(k) = sum_{s,i,n=1..Nt-k} (x(i,n,s)-mu)(x(i,n+k,s)-mu) / (Ns*Nx*(Nt-k)). ', ...
      'rho(k) = C(k)/C(0). Each product stays on one grid point and one forecast start. ', ...
      'Time is not periodic, and this is not a lag-wise Pearson correlation or xcorr default. ', ...
      'No window mean or trend is removed. Finite-sample |rho| may exceed 1 and is not clipped. ', ...
      'The result describes late-forecast persistence, not an invariant measure or loss of initial-condition memory.'];
  text.moments = 'mean is the pooled mean. STD is the population standard deviation, std(values,1).';
end

function [w2, w3] = probe_case_c(t, forcing)
  x = [1; 1; 0; 0; 0];
  y = [0; 1; 0; 0; 0];
  dx = lorenz96(x, forcing, t, 'C') - lorenz96(x, forcing, t, 'A');
  dy = lorenz96(y, forcing, t, 'C') - lorenz96(y, forcing, t, 'A');
  w2 = dx(2) - dy(2);
  z = [1; 0; 1; 0; 0];
  dz = lorenz96(z, forcing, t, 'C') - lorenz96(z, forcing, t, 'A');
  w3 = dz(2);
end

function [idx, late_leads] = late_lead_index(lead_days, late_range)
  if ~window_inside(lead_days, late_range)
    error('late_lead_days endpoints are not on the saved truth lead grid.');
  end
  idx = find(lead_days >= late_range(1) - 1e-8 & lead_days <= late_range(2) + 1e-8);
  late_leads = lead_days(idx);
  if isempty(idx) || any(diff(late_leads) <= 0) ...
      || abs(late_leads(1) - late_range(1)) > 1e-8 ...
      || abs(late_leads(end) - late_range(2)) > 1e-8
    error('Late-window lead selection is not the requested closed interval.');
  end
end

function fig = reduce_spectral(states, perfect, skill_fig, stats_fig, runs, inputs, ...
    forecast_days, start_interval_days, burnin_days, late_lead_days)
  setup = struct();
  setup.labels = {'DA', 'DA + RSINDy', 'DA + RSINDy + PE', 'DA + RSINDy + PE + OL'};
  setup.legacy_labels = {runs.label};
  setup.colors = [0 0 0; 55 105 190; 230 159 0; 205 75 45]/255;
  setup.truth_color = [0.55 0.55 0.55];
  setup.ramp_days = [270 360; 810 900; 1260 1350];
  setup.forecast_days = forecast_days;
  setup.start_interval_days = start_interval_days;
  setup.burnin_days = burnin_days;
  setup.late_lead_days = late_lead_days;
  cache = states; % In-memory view of the shared forecasts; never a disk cache.
  cache.Nx = size(states.truth_state, 1);
  cache.cycles = states.starts.cycle;
  cache.truth_idx = repmat(states.starts.truth_idx, numel(runs), 1);
  cache.valid_days = states.absolute_days;
  cache.lead_days_all = perfect.lead_days;
  [cache.late_idx, ~] = late_lead_index(perfect.lead_days, late_lead_days);
  cache.rmse_all = perfect.rmse(:, :, 1:numel(runs));
  cache.valid_weights = zeros(3, numel(cache.lead_days), numel(cache.start_days));
  for s = 1:numel(cache.start_days)
    for l = 1:numel(cache.lead_days)
      cache.valid_weights(:, l, s) = true_weights(runs(1).results.MODEL.mdl_FF, ...
          cache.valid_days(l, s)*24*runs(1).results.MODEL.mdl_1h, cache.Nx);
    end
  end
  cache.checks.truth_step_max_error = skill_fig.truth_model_check.max_abs_error;
  cache.checks.truth_init_zero_day_rmse_max = states.truth_init_zero_day_rmse_max;
  cache.checks.case_definition_version = arrayfun(@(r) r.results.case_definition_version, runs).';
  fig = reduce_spectral_windows(cache, setup, skill_fig, stats_fig);
  fig.meta.sources = inputs;
end

function fig = reduce_spectral_windows(cache, setup, skill_fig, stats_fig)
Nx = cache.Nx;
if mod(Nx, 2) ~= 0
  error('The one-sided spectrum below assumes an even number of grid points.');
end
n_exp = numel(setup.labels);
n_start = numel(cache.start_days);
truth = cache.truth_state;
method = cache.method_state;

checks = cache.checks;
checks.n_start = n_start;
checks.n_lead = numel(cache.lead_days);
checks.lead_spacing_days = unique(round(diff(cache.lead_days) * 1e9) / 1e9).';
checks.same_starts_all_methods = all(cache.cycles == cache.cycles(1, :), 'all') ...
    && all(cache.truth_idx == cache.truth_idx(1, :), 'all');
checks.valid_minus_start_minus_lead_max_abs = ...
    max(abs(cache.valid_days - cache.start_days - cache.lead_days), [], 'all');
if checks.valid_minus_start_minus_lead_max_abs > 1e-9
  error('Valid time is not start time + lead time.');
end
checks.truth_nonfinite = nnz(~isfinite(truth));
checks.method_nonfinite = reshape(sum(~isfinite(method), [1 2 3]), 1, []);
checks.method_starts_nonfinite = reshape(sum(any(~isfinite(method), [1 2]), 3), 1, []);
checks.method_max_abs_state = reshape(max(abs(method), [], [1 2 3]), 1, []);
checks.truth_max_abs_state = max(abs(truth), [], 'all');
checks.nonfinite_policy = ['No sample is removed. A non-finite value makes every statistic ', ...
    'of that method NaN, so all methods always share the same samples.'];
checks.spectrum_synthetic = assert_spectrum_definition(Nx);
checks.decomposition_synthetic = assert_decomposition_definition();

groups = regime_groups(cache, setup);
fprintf('\nEvaluation windows (valid days start+20 to start+30) and Case C:\n');
for g = 1:numel(groups)
  fprintf('  %-11s %3d starts  %s\n', groups(g).name, groups(g).n_start, groups(g).description);
end

for g = 1:numel(groups)
  groups(g).stats = [];
  if groups(g).n_start > 0
    groups(g).stats = window_statistics(truth, method, cache.lead_days, groups(g).start_idx, ...
        cache.rmse_all(cache.late_idx, :, :));
  end
end
groups = groups([groups.n_start] > 0);
main = groups(strcmp({groups.name}, 'all')).stats;
checks.truth_moments_identical_across_methods = ...
    all(main.lead.mu_t == main.lead.mu_t(:, 1), 'all') && all(main.lead.var_t == main.lead.var_t(:, 1), 'all');
if ~checks.truth_moments_identical_across_methods
  error('Truth moments differ between methods, so the samples are not shared.');
end
checks.max_rel_decomposition_residual = max(main.decomp_rel_residual_max);
checks.max_rel_spectrum_variance_residual = max(main.spectrum_rel_residual_max);
checks.max_rel_total_variance_residual = max(main.total_variance_rel_residual_max);
if checks.max_rel_decomposition_residual > 1e-10 || checks.max_rel_spectrum_variance_residual > 1e-10 ...
    || checks.max_rel_total_variance_residual > 1e-10
  error('An identity check failed (decomposition %.3g, spectrum %.3g, total variance %.3g).', ...
      checks.max_rel_decomposition_residual, checks.max_rel_spectrum_variance_residual, ...
      checks.max_rel_total_variance_residual);
end

% Cross-check against the other products from this very same integration.
mean_rmse_all = squeeze(mean(cache.rmse_all, 2));
existing = skill_fig.panels(1).mean_rmse(:, 1:n_exp);
checks.fig4 = struct('compared', true, 'max_abs_all_leads', finite_max_abs(existing, mean_rmse_all), ...
    'max_abs_late_leads', finite_max_abs(existing(cache.late_idx, :), mean_rmse_all(cache.late_idx, :)));
assert(isequaln(existing, mean_rmse_all), 'Skill/spectral RMSE mismatch.');
values = [{truth}, arrayfun(@(e) method(:, :, :, e), 1:n_exp, 'UniformOutput', false)];
d_mean = zeros(1, numel(values)); d_std = d_mean;
for i = 1:numel(values)
  if stats_fig.series(i).valid
    d_mean(i) = abs(mean(values{i}(:))-stats_fig.series(i).mean);
    d_std(i) = abs(std(values{i}(:), 1)-stats_fig.series(i).std);
  else
    assert(any(~isfinite(values{i}), 'all'), 'Nonfinite policies differ.');
  end
end
checks.fig5 = struct('compared', true, 'max_abs_mean', max(d_mean), 'max_abs_std', max(d_std));
assert(max(d_mean) < 1e-12 && max(d_std) < 1e-12, 'Statistics/spectral moments mismatch.');

fig = struct();
fig.meta = package_meta(setup, cache);
fig.labels = setup.labels;
fig.legacy_labels = setup.legacy_labels;
fig.colors = setup.colors;
fig.truth_color = setup.truth_color;
fig.title = 'Spectral Characteristics and Error Decomposition of Long-Range Forecasts';
fig.case_name = 'C';
fig.Nx = Nx;
fig.k = (1:Nx / 2).';
fig.lead_days = cache.lead_days;
fig.start_days = cache.start_days;
fig.cycles = cache.cycles(1, :);
fig.truth_idx = cache.truth_idx(1, :);
fig.valid_days = cache.valid_days;
fig.valid_weights_range = reshape(max(cache.valid_weights, [], 2) - min(cache.valid_weights, [], 2), ...
    3, n_start);
fig.main = main;
fig.groups = rmfield(groups, 'start_idx');
for g = 1:numel(groups)
  fig.groups(g).start_index = groups(g).start_idx;
end
fig.mean_rmse_all_leads = mean_rmse_all;
fig.lead_days_all = cache.lead_days_all;
fig.checks = checks;
print_summary(fig);
end

function st = window_statistics(truth, method, lead_days, idx, rmse_late)
% Every statistic below uses the same starts idx, all grid points, and all leads.
truth = truth(:, :, idx);
method = method(:, :, idx, :);
rmse_late = rmse_late(:, idx, :);
[Nx, n_lead, n_start] = size(truth);
n_exp = size(method, 4);
n_k = Nx / 2;

st = struct();
st.n_start = n_start;
st.n_samples_per_lead = Nx * n_start;
st.n_samples_spectrum = n_lead * n_start;

% (a) One-sided spatial power spectrum of x - mean_i(x).
[st.E_truth, st.E_truth_lead, res_t] = mean_spectrum(truth);
st.E = zeros(n_k, n_exp);
st.E_lead = zeros(n_k, n_lead, n_exp);
st.spectrum_rel_residual_max = zeros(1, n_exp + 1);
st.spectrum_rel_residual_max(1) = res_t;
for e = 1:n_exp
  [st.E(:, e), st.E_lead(:, :, e), st.spectrum_rel_residual_max(e + 1)] = mean_spectrum(method(:, :, :, e));
end
st.spatial_variance_truth = sum(st.E_truth);
st.spatial_variance = sum(st.E, 1);

% (b) Ratio of averaged spectra. Bins where the truth power is not clearly positive stay NaN.
st.ratio_threshold = 1e-12 * max(st.E_truth);
st.ratio_undefined = ~(st.E_truth > st.ratio_threshold);
st.R = st.E ./ st.E_truth;
st.R(st.ratio_undefined, :) = NaN;
st.min_E_truth = min(st.E_truth);

% (c) Per-lead pooled moments over starts x grid points, ddof = 0.
fields = {'mu_f', 'mu_t', 'var_f', 'var_t', 'cov', 'corr', 'B', 'V', 'C', 'mse', 'mse_sum', ...
    'within_f', 'between_f', 'within_t', 'between_t', 'mean_spatial_rmse'};
for i = 1:numel(fields)
  st.lead.(fields{i}) = nan(n_lead, n_exp);
end
st.decomp_rel_residual_max = zeros(1, n_exp);
st.total_variance_rel_residual_max = zeros(1, n_exp);
for e = 1:n_exp
  for l = 1:n_lead
    t = reshape(truth(:, l, :), Nx, n_start);
    f = reshape(method(:, l, :, e), Nx, n_start);
    m = moments(f(:), t(:));
    [w_f, b_f] = variance_split(f);
    [w_t, b_t] = variance_split(t);
    st.lead.mu_f(l, e) = m.mu_f;
    st.lead.mu_t(l, e) = m.mu_t;
    st.lead.var_f(l, e) = m.var_f;
    st.lead.var_t(l, e) = m.var_t;
    st.lead.cov(l, e) = m.cov;
    st.lead.corr(l, e) = m.corr;
    st.lead.B(l, e) = m.B;
    st.lead.V(l, e) = m.V;
    st.lead.C(l, e) = m.C;
    st.lead.mse(l, e) = m.mse;
    st.lead.mse_sum(l, e) = m.B + m.V + m.C;
    st.lead.within_f(l, e) = w_f;
    st.lead.between_f(l, e) = b_f;
    st.lead.within_t(l, e) = w_t;
    st.lead.between_t(l, e) = b_t;
    st.lead.mean_spatial_rmse(l, e) = mean(rmse_late(l, :, e));
    st.total_variance_rel_residual_max(e) = max(st.total_variance_rel_residual_max(e), ...
        max(abs(w_f + b_f - m.var_f) / m.var_f, abs(w_t + b_t - m.var_t) / m.var_t));
  end
  st.decomp_rel_residual_max(e) = max(abs(st.lead.mse_sum(:, e) - st.lead.mse(:, e)) ./ st.lead.mse(:, e));
end
% Spatial MSE per start from the cached trajectories must equal the pooled MSE.
st.rmse_cache_rel_residual_max = max(abs(squeeze(mean(rmse_late.^2, 2)) - st.lead.mse) ./ st.lead.mse, [], 'all');
if st.rmse_cache_rel_residual_max > 1e-10
  error('Per-start spatial RMSE and the pooled MSE disagree (%.3g).', st.rmse_cache_rel_residual_max);
end

% Lead averages with equal weight per lead.
for i = 1:numel(fields)
  st.avg.(fields{i}) = mean(st.lead.(fields{i}), 1);
end
st.avg.corr_defined_leads = sum(isfinite(st.lead.corr), 1);
st.rmse_forms = struct( ...
    'sqrt_mean_mse', sqrt(mean(st.lead.mse, 1)), ...
    'mean_sqrt_mse', mean(sqrt(st.lead.mse), 1), ...
    'mean_mean_spatial_rmse', mean(st.lead.mean_spatial_rmse, 1));
st.lead_days = lead_days(:);
end

function [E, E_lead, rel_residual] = mean_spectrum(x)
% X_k = (1/N) sum_j x'_j exp(-2 pi i j k / N). P(k) = 2|X_k|^2 for k = 1..N/2-1,
% |X_{N/2}|^2 at Nyquist. Then sum_k P(k) = mean_j x'_j^2.
[N, n_lead, ~] = size(x);
xp = x - mean(x, 1);
X = fft(xp, [], 1) / N;
P = abs(X(2:N / 2 + 1, :, :)).^2;
P(1:end - 1, :, :) = 2 * P(1:end - 1, :, :);
spatial_var = mean(xp.^2, 1);
rel_residual = max(abs(sum(P, 1) - spatial_var) ./ spatial_var, [], 'all');
E_lead = reshape(mean(P, 3), N / 2, n_lead);
E = mean(E_lead, 2);
end

function m = moments(f, t)
m.mu_f = mean(f);
m.mu_t = mean(t);
df = f - m.mu_f;
dt = t - m.mu_t;
m.var_f = mean(df.^2);
m.var_t = mean(dt.^2);
m.cov = mean(df .* dt);
if m.var_f > 0 && m.var_t > 0
  m.corr = m.cov / sqrt(m.var_f * m.var_t);
else
  m.corr = NaN;
end
m.B = (m.mu_f - m.mu_t)^2;
m.V = m.var_f + m.var_t;
m.C = -2 * m.cov;
m.mse = mean((f - t).^2);
end

function [within, between] = variance_split(x)
% Pooled variance = mean over starts of the spatial variance (what (a) sums)
% + variance over starts of the spatial mean.
snapshot_mean = mean(x, 1);
within = mean(mean((x - snapshot_mean).^2, 1));
between = mean((snapshot_mean - mean(x(:))).^2);
end

function result = assert_spectrum_definition(N)
x = randn(RandStream('mt19937ar', 'Seed', 1), N, 3, 2);
[E, ~, residual] = mean_spectrum(x);
k0 = 3;
wave = cos(2 * pi * k0 * (0:N - 1).' / N);
[Ew, ~, ~] = mean_spectrum(wave);
nyq = (-1).^(0:N - 1).';
[En, ~, ~] = mean_spectrum(nyq);
if residual > 1e-12 || abs(Ew(k0) - 0.5) > 1e-12 || abs(sum(Ew) - 0.5) > 1e-12 ...
    || abs(En(end) - 1) > 1e-12 || abs(sum(En) - 1) > 1e-12 || numel(E) ~= N / 2
  error('Synthetic spectrum check failed.');
end
result = 'cos(k=3): P(3)=0.5=variance; (-1)^j: P(20)=1=variance; random: sum P = variance.';
end

function result = assert_decomposition_definition()
f = [1; 2; 4; 7];
t = [2; 2; 3; 9];
m = moments(f, t);
if abs(m.B + m.V + m.C - mean((f - t).^2)) > 1e-12 || abs(m.var_f - var(f, 1)) > 1e-12
  error('Synthetic MSE decomposition failed.');
end
c = moments([1; 1; 1], [1; 2; 3]);
if isfinite(c.corr)
  error('A constant forecast must leave the correlation undefined.');
end
result = 'B+V+C equals the direct MSE; var uses ddof=0; zero variance gives corr = NaN.';
end

function groups = regime_groups(cache, setup)
% Each start is placed by its whole valid window [start+20, start+30] (closed).
ramps = setup.ramp_days;
lo = cache.start_days + setup.late_lead_days(1);
hi = cache.start_days + setup.late_lead_days(2);
n = numel(lo);
in_ramp = false(size(ramps, 1), n);
for r = 1:size(ramps, 1)
  in_ramp(r, :) = hi > ramps(r, 1) & lo < ramps(r, 2);
end
stable = ~any(in_ramp, 1);
weight_range = max(cache.valid_weights, [], 2) - min(cache.valid_weights, [], 2);
flat = reshape(all(weight_range <= 1e-12, 1), 1, n);
if ~isequal(stable, flat)
  error('Window placement from the ramp days disagrees with the lorenz96 coefficients.');
end
plateaus = [ramps(1, 2) ramps(2, 1); ramps(2, 2) ramps(3, 1); ramps(3, 2) inf];
in_plateau = false(size(plateaus, 1), n);
for p = 1:size(plateaus, 1)
  in_plateau(p, :) = lo >= plateaus(p, 1) & hi <= plateaus(p, 2);
end
if any(sum(in_plateau, 1) + sum(in_ramp, 1) == 0)
  error('A start window lies before the first shift and has no group.');
end

defs = { ...
    'all', 1:n, sprintf('All %d starts, pooled across regimes and transitions', n)
    'T1', find(in_ramp(1, :)), 'Overlaps 270-360 d: second term rises'
    'P2', find(in_plateau(1, :)), 'Inside 360-810 d: first + second terms'
    'T2', find(in_ramp(2, :)), 'Overlaps 810-900 d: third term rises'
    'P3', find(in_plateau(2, :)), 'Inside 900-1260 d: first + second + third terms'
    'T3', find(in_ramp(3, :)), 'Overlaps 1260-1350 d: second term decays'
    'P4', find(in_plateau(3, :)), 'Inside 1350-1825 d: first + third terms'
    'transition', find(any(in_ramp, 1)), 'T1, T2, and T3 pooled'};
groups = struct('name', defs(:, 1), 'start_idx', defs(:, 2), 'description', defs(:, 3));
for g = 1:numel(groups)
  groups(g).n_start = numel(groups(g).start_idx);
  groups(g).start_days = cache.start_days(groups(g).start_idx);
  groups(g).valid_day_range = [min(lo(groups(g).start_idx)), max(hi(groups(g).start_idx))];
end
parts = [groups(ismember({groups.name}, {'T1', 'P2', 'T2', 'P3', 'T3', 'P4'})).start_idx];
if ~isequal(sort(parts), 1:n)
  error('The six regime groups do not partition the starts exactly once.');
end
end

%% Records
function meta = package_meta(setup, cache)
meta = struct();
meta.figure = 'Spectral Characteristics and Error Decomposition of Long-Range Forecasts';
meta.case = 'C';
meta.exported = datestr(now, 'yyyy-mm-dd HH:MM:SS');
meta.matlab_version = version;
meta.experiment = ['Case C, 5 years, ensemble 40, Lorenz-96 Nx = 40, F = 8. RSINDy runs: pm = 12, ', ...
    'common selection rate 0.2. Outer Loop: olm/olw = 1/1. Method labels follow the paper; ', ...
    'legacy labels are Conventional DA, SINDy, SINDy + PE, SINDy + PE + OL.'];
meta.forecast = ['One deterministic free forecast per method and start, integrated by RK4 (dt = 0.01) ', ...
    'from the saved truth (nature run) at the start. DA uses the human Lorenz-96 model; ', ...
    'RSINDy methods add theta_full at the start, held fixed. Ensemble members are not saved and are not used. ', ...
    'This is the forecast of compute_forecasts: shared truth-initialized trajectories.'];
meta.samples = sprintf(['%d common starts from day %.2f every %g days (first shared snapshot at or after ', ...
    'day %g whose %g-day forecast fits in the run). Leads %g-%g days inclusive at %.2f-day spacing (%d leads). ', ...
    'Truth is results.truth at valid time = start + lead, identical in all four runs. ', ...
    'Adjacent starts share the valid time start+30 = next start+20; such samples are kept once per start.'], ...
    numel(cache.start_days), cache.start_days(1), setup.start_interval_days, setup.burnin_days, ...
    setup.forecast_days, setup.late_lead_days, cache.lead_days(2) - cache.lead_days(1), numel(cache.lead_days));
meta.spectrum = ['x'' = x - mean_i x for each start and lead. X_k = fft(x'')/N with N = 40. ', ...
    'P(k) = 2|X_k|^2 for k = 1..19 and |X_20|^2 at Nyquist, so sum_k P(k) = mean_i x''^2. ', ...
    'E(k) is the mean of P(k) over starts and leads 20-30 d with equal weights. Truth uses the same samples.'];
meta.ratio = ['R_m(k) = E_m(k) / E_truth(k), a ratio of the averaged spectra, not an average of per-sample ratios. ', ...
    'A bin with E_truth(k) <= 1e-12 max_k E_truth would be NaN; no constant is added.'];
meta.decomposition = ['At each lead l, samples are the 150 starts x 40 grid points of the raw forecast f and truth t ', ...
    '(no spatial mean removed). mu, var, and cov use the same samples and equal weights, ddof = 0. ', ...
    'B = (mu_f - mu_t)^2, V = var_f + var_t, C = -2 cov(f, t), MSE = mean((f - t)^2) = B + V + C. ', ...
    'Each term is then averaged over the 201 leads. corr = cov / sqrt(var_f var_t), NaN if a variance is zero.'];
meta.variance_note = ['var at a lead = within + between: within is the mean over starts of the spatial variance ', ...
    '(the quantity whose lead average equals sum_k E(k) in panel a); between is the variance over starts of ', ...
    'the spatial mean. Panel (c) therefore also contains variability of the spatial mean across starts and regimes.'];
meta.rmse_note = ['Existing RMSE (perfect-initialization forecast skill) is the spatial RMSE of each start averaged over starts. ', ...
    'sqrt(<MSE_l>_l), <sqrt(MSE_l)>_l, and <mean_s RMSE_{l,s}>_l are stored separately and differ by Jensen''s inequality.'];
meta.regimes = ['Case C in core/lorenz96.m: second term rises over 270-360 d and decays over 1260-1350 d; ', ...
    'third term rises over 810-900 d. A start belongs to T1/T2/T3 if its valid window overlaps a ramp, otherwise to ', ...
    'the plateau P2/P3/P4 that contains it. The main figure pools all 150 starts; groups are stored separately.'];
meta.units = 'E: state units squared. R, corr: dimensionless. B, V, C, MSE, var, cov: state units squared. Days for time.';
end

function print_summary(fig)
c = fig.checks;
fprintf('\nChecks\n');
fprintf('  starts %d, leads %d (spacing %s d), same starts in all methods %d\n', ...
    c.n_start, c.n_lead, mat2str(c.lead_spacing_days), c.same_starts_all_methods);
fprintf('  truth one-cycle error %.2e, truth-init 0-day RMSE %.2e, case versions %s\n', ...
    c.truth_step_max_error, c.truth_init_zero_day_rmse_max, mat2str(c.case_definition_version));
fprintf('  non-finite: truth %d, methods %s; max |x|: truth %.2f, methods %s\n', ...
    c.truth_nonfinite, mat2str(c.method_nonfinite), c.truth_max_abs_state, ...
    mat2str(c.method_max_abs_state, 4));
fprintf('  max relative residual: B+V+C vs MSE %.2e, sum_k P vs spatial variance %.2e, within+between %.2e\n', ...
    c.max_rel_decomposition_residual, c.max_rel_spectrum_variance_residual, c.max_rel_total_variance_residual);
if c.fig4.compared
  fprintf('  Perfect-init skill mean RMSE: max |diff| %.2e (all leads), %.2e (20-30 d)\n', ...
      c.fig4.max_abs_all_leads, c.fig4.max_abs_late_leads);
end
if c.fig5.compared
  fprintf('  Figure 5 pooled mean / STD: max |diff| %.2e / %.2e\n', c.fig5.max_abs_mean, c.fig5.max_abs_std);
end
for g = 1:numel(fig.groups)
  st = fig.groups(g).stats;
  fprintf('\n[%s] %d starts: %s\n', fig.groups(g).name, st.n_start, fig.groups(g).description);
  fprintf('  %-24s %8s %8s %8s %8s %8s %8s %7s %8s %8s %8s\n', 'method', 'B', 'V', 'C', 'MSE', ...
      'var_f', 'var_t', 'corr', 'sqrtMSE', 'meanRMSE', 'sumE');
  fprintf('  %-24s %8s %8s %8s %8s %8s %8.3f %7s %8s %8s %8.3f\n', 'Truth', '', '', '', '', '', ...
      st.avg.var_t(1), '', '', '', st.spatial_variance_truth);
  for e = 1:numel(fig.labels)
    fprintf('  %-24s %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f %7.3f %8.3f %8.3f %8.3f\n', fig.labels{e}, ...
        st.avg.B(e), st.avg.V(e), st.avg.C(e), st.avg.mse(e), st.avg.var_f(e), st.avg.var_t(e), ...
        st.avg.corr(e), st.rmse_forms.sqrt_mean_mse(e), st.rmse_forms.mean_mean_spatial_rmse(e), ...
        st.spatial_variance(e));
  end
end
end

%% Shared helpers
function w = true_weights(F, t, Nx)
% Recover the three Case C coefficients from lorenz96 by a mixed difference at grid 2.
pairs = [0 1; -1 0; -1 1];
correction = @(x) lorenz96(x, F, t, 'C') - lorenz96(x, F, t, 'X');
w = zeros(3, 1);
z = zeros(Nx, 1);
for q = 1:3
  a = z;
  b = z;
  a(2 + pairs(q, 1)) = 1;
  b(2 + pairs(q, 2)) = 1;
  mixed = correction(a + b) - correction(a) - correction(b) + correction(z);
  w(q) = mixed(2);
end
end
