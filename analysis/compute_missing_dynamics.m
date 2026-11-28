clear all; close all;

% COMPUTE_MISSING_DYNAMICS  Evaluate learned corrections on the saved truth (Case C).
% Input: results/experiments.
% Output: results/analysis/missing_dynamics_C.mat (Fig. 6 data).
% Uses common coefficient snapshots; no free-forecast integration is needed.

repo_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo_dir, 'core'));
data_dir = fullfile(repo_dir, 'results', 'experiments');
out_dir = fullfile(repo_dir, 'results', 'analysis');

labels = {'Conventional DA', 'SINDy', 'SINDy + PE', 'SINDy + PE + OL'};
colors = [0 0 0; 55 105 190; 230 159 0; 205 75 45] / 255;
rels = { ...
    'ens40_sindy0_pe0_ol0_olm999_olw999_pm999_cs999_ey05_hcC.mat', ...
    'ens40_sindy1_pe0_ol0_olm999_olw999_pm012_cs020_ey05_hcC.mat', ...
    'ens40_sindy1_pe1_ol0_olm999_olw999_pm012_cs020_ey05_hcC.mat', ...
    'ens40_sindy1_pe1_ol1_olm001_olw001_pm012_cs020_ey05_hcC.mat'};
is_sindy = [false, true, true, true];
% The Conventional DA file was tagged version 5 but its saved truth must be
% bitwise identical to the version-6 runs (checked below); its g_hat is zero.
accepted_versions = {[5 6], 6, 6, 6};
n_exp = numel(rels);
ref = find(is_sindy, 1);

fig = empty_fig('C', 'True versus estimated model-error tendency on the saved truth, four methods in one panel.');
fig.meta.panels = {'Single panel: Conventional DA, SINDy, SINDy + PE, SINDy + PE + OL overlaid.'};
fig.meta.experiment = ['Case C, 5 years, ensemble 40. SINDy runs: pm = 12, common selection rate 0.2. ', ...
    'Outer Loop: olm/olw = 1/1.'];
fig.meta.evaluation = ['Forecast-snapshot times present in all four runs (every 10 DA cycles), ', ...
    'from the first to the last common snapshot. No burn-in is removed. ', ...
    'Coefficients are not interpolated, and no later coefficient is applied to an earlier time.'];
fig.meta.coefficient_timing = ['theta_hat(t) is forecast_snapshots.theta_full at cycle t: ', ...
    'fixed entries plus, with PE, the ensemble mean of the PE coefficients after that cycle''s ETKF analysis ', ...
    '(after RTPP, learning rate, and common-term tying). An Outer Loop update scheduled at that cycle ', ...
    'was applied before the analysis. These are the coefficients used for the forecast from t. ', ...
    'Without PE or Outer Loop (SINDy), theta_full is the pretrained coefficient. ', ...
    'Conventional DA has no correction, so g_hat = 0.'];
fig.meta.aggregation = ['Samples are grid points x common snapshot times. ', ...
    'RMSE = sqrt(mean((g_hat - g_true).^2)). ', ...
    'R2 = 1 - sum((g_hat - g_true).^2) / sum((g_true - mean(g_true)).^2), not a squared correlation. ', ...
    'Samples where g_true or any g_hat is non-finite are removed from all four methods and counted.'];
fig.meta.units = 'time_days: days. g_true, g_hat, rmse: state units per model time unit. r2: dimensionless.';

R = cell(1, n_exp);
case_versions = zeros(1, n_exp);
for e = 1:n_exp
  path = fullfile(data_dir, rels{e});
  info = dir(path);
  assert(~isempty(info), 'Missing experiment: %s', path);
  fig.meta.sources(end + 1) = struct('path', path, 'bytes', info.bytes, 'modified', info.date);
  fprintf('Reading %s\n', path);
  S = load(path, 'results');
  R{e} = S.results;
  if ~strcmpi(char(R{e}.MODEL.hidden_case), 'C') || ~isfield(R{e}, 'case_definition_version') ...
      || ~ismember(R{e}.case_definition_version, accepted_versions{e})
    error('%s is not a Case C result with an accepted case_definition_version.', rels{e});
  end
  case_versions(e) = R{e}.case_definition_version;
  if R{e}.SINDY.use_sindy ~= is_sindy(e) ...
      || logical(R{e}.SINDY.use_parameter_estimation) ~= ismember(e, [3 4]) ...
      || logical(R{e}.SINDY.use_outerloop) ~= (e == 4)
    error('SINDY.use_sindy in %s does not match the method label.', rels{e});
  end
end
MODEL = R{ref}.MODEL;
for e = 1:n_exp
  if ~isequal(R{e}.MODEL, MODEL) || ~isequal(R{e}.OBS, R{ref}.OBS) || ~isequal(R{e}.DA, R{ref}.DA) ...
      || R{e}.SINDY.pretrain_months ~= R{ref}.SINDY.pretrain_months
    error('MODEL, OBS, DA, or pretrain_months in %s differ from %s.', rels{e}, rels{ref});
  end
  if ~isequal(R{e}.time, R{ref}.time) || ~isequal(R{e}.truth, R{ref}.truth)
    error('Saved truth or time in %s differs from %s.', rels{e}, rels{ref});
  end
end

Nx = MODEL.mdl_Nx;
F = MODEL.mdl_FF;
model_day = 24 * MODEL.mdl_1h;
step_per_cycle = round(R{ref}.OBS.obs_freq / MODEL.mdl_dt);
fs = cellfun(@(r) r.forecast_snapshots, R, 'UniformOutput', false);
cycle = fs{1}.cycle;
for e = 2:n_exp
  cycle = intersect(cycle, fs{e}.cycle);
end
snap_idx = zeros(numel(cycle), n_exp);
for e = 1:n_exp
  [~, snap_idx(:, e)] = ismember(cycle, fs{e}.cycle);
end
t = R{ref}.time(cycle);
for e = 1:n_exp
  k = snap_idx(:, e).';
  if ~isequal(fs{e}.cycle(k), cycle) || any(mod(cycle, fs{e}.interval) ~= 0) ...
      || ~isequal(fs{e}.time(k), t) || ~isequal(fs{e}.truth_idx(k), (cycle - 1) * step_per_cycle + 1)
    error('Snapshot cycle, time, or truth index does not match the saved truth in %s.', rels{e});
  end
end
n_t = numel(cycle);
assert(n_t > 0, 'No common snapshots.');
x_true = R{ref}.truth(:, cycle);
fprintf('Common snapshots: %d (per run: %s), day %.2f to %.2f\n', n_t, ...
    mat2str(cellfun(@(s) numel(s.cycle), fs)), t(1) / model_day, t(end) / model_day);

% Case C schedule from lorenz96 at the transition days.
check_days = [270, 360, 810, 900, 1260, 1350];
expected = [0.2 0 0; 0.2 0.15 0; 0.2 0.15 0; 0.2 0.15 0.10; 0.2 0.15 0.10; 0.2 0 0.10].';
check_weights = zeros(3, numel(check_days));
for d = 1:numel(check_days)
  check_weights(:, d) = true_weights(F, check_days(d) * model_day, Nx);
end
if max(abs(check_weights(:) - expected(:))) > 1e-12
  error('lorenz96 Case C weights do not match the 270/810/1260-day definition.');
end

% Saved truth (identical in all runs) must follow the same Case C model: one cycle from each snapshot.
l96_truth = @(x, tt) lorenz96(x, F, tt, 'C');
has_next = cycle < size(R{ref}.truth, 2);
truth_step_error = 0;
for k = find(has_next)
  traj = integrate_model_trajectory(l96_truth, x_true(:, k), t(k), MODEL.mdl_dt, step_per_cycle + 1);
  residual = traj(:, end) - R{ref}.truth(:, cycle(k) + 1);
  assert(all(isfinite(residual)), 'Non-finite truth-step residual.');
  truth_step_error = max(truth_step_error, max(abs(residual)));
end
if truth_step_error > 1e-9
  error('Saved truth is not reproduced by the current Case C model (max error %g).', truth_step_error);
end

terms = cell(1, n_exp);
names = cell(1, n_exp);
entries = cell(3, n_exp);
pairs = [0 1; -1 0; -1 1];
for e = 1:n_exp
  names{e} = cellstr(string(fs{e}.feature_names(:)));
  if ~is_sindy(e)
    if ~isempty(names{e}) || any(cellfun(@(c) size(c, 2), fs{e}.theta_full(snap_idx(:, e))) ~= 0)
      error('%s is labelled Conventional DA but stores SINDy features or coefficients.', rels{e});
    end
    continue;
  end
  terms{e} = parse_sindy_features(names{e}, Nx);
  for q = 1:size(pairs, 1)
    entries{q, e} = term_entries(terms{e}, Nx, pairs(q, :));
  end
end
same_feature_names = isequal(names{is_sindy});

g_true = zeros(Nx, n_t);
g_oracle = zeros(Nx, n_t, n_exp);
g_hat = zeros(Nx, n_t, n_exp);
w_true = zeros(3, n_t);
for k = 1:n_t
  x = x_true(:, k);
  g_true(:, k) = lorenz96(x, F, t(k), 'C') - lorenz96(x, F, t(k));
  w_true(:, k) = true_weights(F, t(k), Nx);
  for e = find(is_sindy)
    C = zeros(Nx, numel(terms{e}));
    for q = 1:size(pairs, 1)
      C(entries{q, e}) = w_true(q, k);
    end
    g_oracle(:, k, e) = eval_sindy_correction_fast(x, C, terms{e});
    theta = full(fs{e}.theta_full{snap_idx(k, e)});
    if ~isequal(size(theta), [Nx, numel(terms{e})])
      error('theta_full size does not match feature_names at cycle %d in %s.', cycle(k), rels{e});
    end
    g_hat(:, k, e) = eval_sindy_correction_fast(x, theta, terms{e});
  end
end
oracle_error = nan(1, n_exp);
for e = find(is_sindy)
  err = g_oracle(:, :, e) - g_true;
  oracle_error(e) = max(abs(err(:)));
  if ~(oracle_error(e) <= 1e-10)
    error('True coefficients on the %s library do not reproduce g_true (max error %g).', labels{e}, oracle_error(e));
  end
end
if any(g_hat(:, :, ~is_sindy) ~= 0, 'all')
  error('Conventional DA correction is not exactly zero.');
end
theta_constant = nan(1, n_exp);
for e = find(is_sindy)
  first = fs{e}.theta_full{snap_idx(1, e)};
  theta_constant(e) = all(cellfun(@(c) isequal(c, first), fs{e}.theta_full(snap_idx(:, e))));
end

valid = isfinite(g_true) & all(isfinite(g_hat), 3);
gt = g_true(valid);
assert(~isempty(gt) && sum((gt - mean(gt)).^2) > 0, 'No valid, varying truth samples.');
rmse = zeros(1, n_exp);
r2 = zeros(1, n_exp);
n_nonfinite = zeros(1, n_exp);
for e = 1:n_exp
  tmp = g_hat(:, :, e);
  n_nonfinite(e) = nnz(~isfinite(tmp));
  [rmse(e), r2(e)] = error_metrics(tmp(valid), gt);
end
[zero_rmse, zero_r2] = error_metrics(zeros(size(gt)), gt);
if ~isequal([rmse(~is_sindy), r2(~is_sindy)], [zero_rmse, zero_r2])
  error('Conventional DA metrics differ from the zero-correction reference.');
end

fig.labels = labels;
fig.colors = colors;
fig.title = 'Recovery of missing model dynamics (Case C)';
fig.x_label = 'True model-error tendency';
fig.y_label = 'Estimated model-error tendency';
fig.cycle = cycle;
fig.time_days = t / model_day;
fig.g_true = g_true;
fig.g_hat = g_hat;
fig.valid = valid;
fig.n_samples = nnz(valid);
fig.n_total = numel(valid);
fig.n_excluded = fig.n_total - fig.n_samples;
fig.n_nonfinite_true = nnz(~isfinite(g_true));
fig.n_nonfinite_hat = n_nonfinite;
fig.rmse = rmse;
fig.r2 = r2;
fig.zero_rmse = zero_rmse;
fig.zero_r2 = zero_r2;
fig.true_weights = w_true;
fig.feature_names = names;
fig.checks.case_definition_version = case_versions;
fig.checks.case_version_note = ['Conventional DA is tagged case_definition_version 5, but its saved truth, time, ', ...
    'MODEL, OBS, and DA are identical to the version-6 runs and pass the truth-step check; its g_hat is zero.'];
fig.checks.case_days = check_days;
fig.checks.case_weights = check_weights;
fig.checks.truth_step_max_error = truth_step_error;
fig.checks.oracle_max_error = oracle_error;
fig.checks.oracle_note = 'Per method; NaN for Conventional DA (no library).';
fig.checks.same_feature_names = same_feature_names;
fig.checks.theta_constant_in_time = theta_constant;
fig.checks.conventional_exact_zero = true;
fig.checks.conventional_equals_zero_reference = true;
fig.checks.n_snapshots = cellfun(@(s) numel(s.cycle), fs);
fig.checks.exp_end_day = R{ref}.time(end) / model_day;

fprintf('Samples: %d valid of %d (non-finite: truth %d, methods %s)\n', ...
    fig.n_samples, fig.n_total, fig.n_nonfinite_true, mat2str(n_nonfinite));
for e = 1:n_exp
  fprintf('%-18s RMSE %.4f  R2 %.4f  oracle %.2e  theta constant %g\n', ...
      labels{e}, rmse(e), r2(e), oracle_error(e), theta_constant(e));
end
fprintf('%-18s RMSE %.4f  R2 %.4f\n', 'Zero correction', zero_rmse, zero_r2);
fprintf('Checks: truth step %.2e, same SINDy feature names %d, case versions %s\n', ...
    truth_step_error, same_feature_names, mat2str(case_versions));

if exist(out_dir, 'dir') ~= 7
  mkdir(out_dir);
end
output_path = fullfile(out_dir, 'missing_dynamics_C.mat');
save(output_path, 'fig');
loaded = load(output_path, 'fig');
assert(isequaln(loaded.fig, fig), 'MAT round-trip mismatch.');
fprintf('Saved %s\n', output_path);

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

function idx = term_entries(terms, Nx, pair)
% Linear indices into theta (Nx x Nfeatures) of x_{i+pair(1)} x_{i+pair(2)} at each grid i.
idx = zeros(Nx, 1);
for i = 1:Nx
  desired = sort(mod(i - 1 + pair, Nx) + 1);
  for j = 1:numel(terms)
    if numel(terms(j).indices) == 2 && all(terms(j).powers == 1) ...
        && isequal(sort(terms(j).indices(:).'), desired)
      idx(i) = sub2ind([Nx, numel(terms)], i, j);
      break;
    end
  end
end
if any(idx == 0)
  error('Feature library is missing x_{i%+d} x_{i%+d}.', pair(1), pair(2));
end
end

function [rmse, r2] = error_metrics(g_hat, g_true)
err = g_hat - g_true;
rmse = sqrt(mean(err.^2));
r2 = 1 - sum(err.^2) / sum((g_true - mean(g_true)).^2);
end

function fig = empty_fig(case_name, summary)
fig = struct();
fig.meta = struct();
fig.meta.figure = 'Recovery of Missing Model Dynamics';
fig.meta.case = case_name;
fig.meta.summary = summary;
fig.meta.exported = datestr(now, 'yyyy-mm-dd HH:MM:SS');
fig.meta.matlab_version = version;
fig.meta.experiment = '';
fig.meta.evaluation = '';
fig.meta.coefficient_timing = '';
fig.meta.aggregation = '';
fig.meta.units = '';
fig.meta.panels = {};
fig.meta.sources = struct('path', {}, 'bytes', {}, 'modified', {});
end
