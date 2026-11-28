clear all; close all;

% COMPUTE_DAPE  DA + PE comparison: known Lorenz-96 (F = 8) plus one constant c.
% Input: results/experiments/ens40_dape_ey05_hc{A,B,C}.mat and the Conventional
%   DA run of the same case. forecast_rmse_{A,B,C}.mat and forecast_skill_{A,B,C}.mat
%   in results/analysis are read only.
% Output: results/analysis/forecast_rmse_dape_{A,B,C}.mat (DA-cycle forecast RMSE, Fig. 3)
%   and results/analysis/forecast_skill_dape_{A,B,C}.mat (30-day forecasts, perfect and
%   analysis initialization). Definitions follow compute_forecast_rmse.m and
%   compute_forecasts.m; c is frozen at its analysis-mean value at each start.
% Draws Figs. 3 and 7 (results/figures/fig3_*.png, fig7_*.png).

%% Settings and paths
repo_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo_dir, 'core'));
data_dir = fullfile(repo_dir, 'results', 'experiments');
out_dir = fullfile(repo_dir, 'results', 'analysis');
fig_dir = fullfile(repo_dir, 'results', 'figures');
if ~isfolder(fig_dir), mkdir(fig_dir); end
cases = {'A', 'B', 'C'};
label = 'DA + PE';
color = [238, 187, 0] / 255; % Yellow (#EEBB00)
da_stem = 'ens40_sindy0_pe0_ol0_olm999_olw999_pm999_cs999_ey05';
dape_stem = 'ens40_dape_ey05';

for c = 1:numel(cases)
  target_case = cases{c};
  fprintf('DA + PE: Case %s\n', target_case);
  ref_rmse = load(fullfile(out_dir, sprintf('forecast_rmse_%s.mat', target_case)), 'fig');
  ref_rmse = ref_rmse.fig;
  ref_skill = load(fullfile(out_dir, sprintf('forecast_skill_%s.mat', target_case)), 'fig');
  ref_skill = ref_skill.fig;
  [R, dape_src] = load_run(data_dir, sprintf('%s_hc%s.mat', dape_stem, target_case));
  [D, da_src] = load_run(data_dir, sprintf('%s_hc%s.mat', da_stem, target_case));

  %% Same truth, observations, and settings as Conventional DA
  assert(strcmpi(char(R.MODEL.hidden_case), target_case), 'Wrong case in %s.', dape_src.path);
  assert(R.SINDY.use_constant_pe && R.SINDY.use_parameter_estimation ...
      && ~R.SINDY.use_outerloop && isequal(R.feature_names, "1"), ...
      '%s is not a constant-c DA + PE run.', dape_src.path);
  assert(isequal(R.truth, D.truth) && isequal(R.time, D.time) ...
      && isequal(R.MODEL, D.MODEL) && isequal(R.OBS, D.OBS) && isequal(R.DA, D.DA), ...
      'Truth, time, MODEL, OBS, or DA differs from Conventional DA.');
  checks = struct();
  checks.obs_identical_to_da = isequaln(R.obs, D.obs);
  assert(checks.obs_identical_to_da, 'Observations differ from Conventional DA.');
  checks.first_forecast_identical_to_da = isequal(R.xf_mean(:, 1), D.xf_mean(:, 1));
  assert(checks.first_forecast_identical_to_da, 'Initial ensemble differs from Conventional DA.');
  c_mean = R.theta_mean;
  checks.c_shared_by_all_variables = all(c_mean == c_mean(1, :), 'all');
  assert(checks.c_shared_by_all_variables, 'c differs between variables.');
  c_mean = c_mean(1, :);

  %% DA-cycle forecast RMSE (compute_forecast_rmse.m definition)
  model_day = 24 * R.MODEL.mdl_1h;
  time_days = R.time(:).' / model_day;
  assert(max(abs(time_days - ref_rmse.time_days)) < 1e-9, 'Time axis differs from Fig. 3 data.');
  series = R.rmse_forecast(:).';
  use = time_days >= ref_rmse.burnin_days & isfinite(series);
  fig = struct();
  fig.meta.case = target_case;
  fig.meta.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');
  fig.meta.matlab_version = version;
  fig.meta.definition = [ref_rmse.meta.definition, ' DA + PE: known Lorenz-96 (F = 8) ', ...
      'plus one constant c shared by all variables, estimated by the ETKF.'];
  fig.meta.sources = dape_src;
  fig.labels = {label};
  fig.colors = color;
  fig.y_label = ref_rmse.y_label;
  fig.burnin_days = ref_rmse.burnin_days;
  fig.time_days = time_days;
  fig.x_lim = ref_rmse.x_lim;
  fig.rmse = series;
  fig.mean_rmse = mean(series(use));
  fig.n_used = nnz(use);
  fig.n_nonfinite = nnz(~isfinite(series));
  fig.c_mean = c_mean;
  fig.checks = checks;
  fprintf('Case %s | %-16s | mean RMSE %.6f | %d samples after day %g | final c %.4f\n', ...
      target_case, label, fig.mean_rmse, fig.n_used, fig.burnin_days, c_mean(end));
  save_redraw(out_dir, sprintf('forecast_rmse_dape_%s.mat', target_case), fig);

  %% 30-day forecasts at the starts of compute_forecasts.m
  da_ids = ref_skill.snap_ids(1, :);
  start_days = ref_skill.start_days;
  fs = R.forecast_snapshots;
  ids = zeros(size(start_days));
  for s = 1:numel(start_days)
    hit = find(abs(fs.time / model_day - start_days(s)) <= 1e-6);
    assert(numel(hit) == 1, 'No unique DA + PE snapshot at day %.4f.', start_days(s));
    ids(s) = hit;
  end
  assert(isequal(fs.cycle(ids), D.forecast_snapshots.cycle(da_ids)) ...
      && isequal(fs.truth_idx(ids), ref_skill.snap_truth_idx), 'Snapshot starts differ.');
  terms = parse_sindy_features(cellstr(fs.feature_names), R.MODEL.mdl_Nx);
  F = R.MODEL.mdl_FF;
  c_start = cellfun(@(th) full(th(1)), fs.theta_full(ids));
  dape_rhs = @(i) @(x, t) lorenz96(x, F, t, 'X', full(fs.theta_full{ids(i)}), terms);
  human_rhs = @(i) @(x, t) lorenz96(x, F, t);

  perfect = forecast_rmse(R, fs, ids, ref_skill.forecast_days, [], dape_rhs);
  analysis = forecast_rmse(R, fs, ids, ref_skill.forecast_days, fs.xa_mean(:, ids), dape_rhs);
  assert(max(abs(perfect.lead_days - ref_skill.lead_days)) < 1e-12, 'Lead grid differs.');
  checks.perfect_zero_day_max = max(perfect.rmse(1, :));
  assert(checks.perfect_zero_day_max <= 1e-12, 'Perfect initialization 0-day RMSE is not zero.');
  checks.analysis_zero_day_vs_rmse_analysis = max(abs(analysis.rmse(1, :) ...
      - R.rmse_analysis(fs.cycle(ids))));
  assert(checks.analysis_zero_day_vs_rmse_analysis <= 1e-8, '0-day RMSE differs from rmse_analysis.');

  % The same integration reproduces the saved Conventional DA and Baseline curves.
  da_fs = D.forecast_snapshots;
  da_analysis = forecast_rmse(D, da_fs, da_ids, ref_skill.forecast_days, da_fs.xa_mean(:, da_ids), human_rhs);
  baseline = forecast_rmse(D, da_fs, da_ids, ref_skill.forecast_days, [], human_rhs);
  checks.reproduce_da_analysis_max_abs = max(abs(da_analysis.mean_rmse ...
      - ref_skill.panels(2).mean_rmse(:, strcmp(ref_skill.panels(2).methods, 'Conventional DA'))));
  checks.reproduce_baseline_perfect_max_abs = max(abs(baseline.mean_rmse ...
      - ref_skill.panels(1).mean_rmse(:, strcmp(ref_skill.panels(1).methods, 'Baseline model'))));
  assert(checks.reproduce_da_analysis_max_abs <= 1e-10 ...
      && checks.reproduce_baseline_perfect_max_abs <= 1e-10, ...
      'Forecast integration does not reproduce forecast_skill_%s.mat.', target_case);

  skill = struct();
  skill.meta = fig.meta;
  skill.meta.sources = [dape_src, da_src];
  skill.meta.definition = [ref_skill.meta.definition, ' DA + PE: Lorenz-96 (F = 8) + c, ', ...
      'with c fixed at the analysis ensemble mean at each start.'];
  skill.forecast_days = ref_skill.forecast_days;
  skill.burnin_days = ref_skill.burnin_days;
  skill.start_interval_days = ref_skill.start_interval_days;
  skill.lead_days = perfect.lead_days;
  skill.start_days = start_days;
  skill.n_start = numel(start_days);
  skill.snap_ids = ids;
  skill.snap_truth_idx = fs.truth_idx(ids);
  skill.c_start = c_start;
  experiments = {perfect, analysis};
  for e = 1:2
    E = experiments{e};
    skill.panels(e) = struct('title', ref_skill.panels(e).title, 'methods', {{label}}, ...
        'mean_rmse', E.mean_rmse, 'line_style', {{'-'}}, 'color', color, ...
        'rmse', E.rmse, 'diverged', E.diverged);
    fprintf('  %s: RMSE %.4f (10 d), %.4f (30 d), diverged %d / %d\n', E.name, ...
        E.mean_rmse(abs(E.lead_days - 10) < 1e-8), E.mean_rmse(end), nnz(E.diverged), skill.n_start);
  end
  skill.checks = checks;
  fprintf('  Reproduced Conventional DA / Baseline curves: max |diff| %.3g / %.3g\n', ...
      checks.reproduce_da_analysis_max_abs, checks.reproduce_baseline_perfect_max_abs);
  save_redraw(out_dir, sprintf('forecast_skill_dape_%s.mat', target_case), skill);
end

%% Fig. 3: DA-cycle (1.2-h) forecast RMSE; legend shows the mean after burnin_days
h = figure('Position', [100 100 900 900]);
tl = tiledlayout(h, numel(cases), 1);
title(tl, '1.2-h forecast RMSE');
y_max = struct('A', 6, 'B', 14, 'C', 20);
for c = 1:numel(cases)
  A = load(fullfile(out_dir, sprintf('forecast_rmse_%s.mat', cases{c}))).fig;
  P = load(fullfile(out_dir, sprintf('forecast_rmse_dape_%s.mat', cases{c}))).fig;
  assert(isequal(A.labels, {'Conventional DA', 'SINDy', 'SINDy+PE', 'SINDy+PE+OL'}) ...
      && isequal(A.time_days, P.time_days), 'Unexpected Fig. 3 data.');
  rmse = [A.rmse(1, :); P.rmse; A.rmse(2:4, :)];
  mean_rmse = [A.mean_rmse(1), P.mean_rmse, A.mean_rmse(2:4)];
  names = {'DA', 'DA + PE', 'DA + RSINDy', 'DA + RSINDy + CE', 'DA + RSINDy + CE + OL'};
  ax = nexttile(tl);
  plot(ax, A.time_days, rmse);
  legend(ax, cellfun(@(n, v) sprintf('%s (mean %.2f)', n, v), names, num2cell(mean_rmse), ...
      'UniformOutput', false), 'Location', 'northwest');
  xlim(ax, A.time_days([1 end]));
  ylim(ax, [0 y_max.(cases{c})]);
  xlabel(ax, 'Time (days)');
  ylabel(ax, A.y_label);
  title(ax, sprintf('Case %s (mean over days >= %g)', cases{c}, A.burnin_days));
  grid(ax, 'on');
end
exportgraphics(h, fullfile(fig_dir, 'fig3_forecast_rmse.png'), 'Resolution', 150);

%% Fig. 7: forecast skill from the saved truth (perfect initialization)
h = figure('Position', [100 100 1400 450]);
tl = tiledlayout(h, 1, numel(cases));
title(tl, 'Forecast skill (perfect initialization)');
names = {'Baseline', 'Baseline + PE', 'Baseline + RSINDy', 'Baseline + RSINDy + CE', ...
         'Baseline + RSINDy + CE + OL'};
for c = 1:numel(cases)
  S = load(fullfile(out_dir, sprintf('forecast_skill_%s.mat', cases{c}))).fig;
  P = load(fullfile(out_dir, sprintf('forecast_skill_dape_%s.mat', cases{c}))).fig;
  base = S.panels(1);
  assert(isequal(base.methods(1:4), {'Baseline model', 'SINDy', 'SINDy + PE', 'SINDy + PE + OL'}) ...
      && isequal(P.lead_days, S.lead_days) && isequal(P.start_days, S.start_days), ...
      'Unexpected Fig. 7 data.');
  skill_rmse = [base.mean_rmse(:, 1), P.panels(1).mean_rmse, base.mean_rmse(:, 2:4)];
  ax = nexttile(tl);
  plot(ax, S.lead_days, skill_rmse);
  xlim(ax, [0 S.forecast_days]);
  xlabel(ax, 'Forecast lead time (days)');
  ylabel(ax, 'Mean RMSE');
  title(ax, sprintf('Case %s (%d starts)', cases{c}, S.n_start));
  grid(ax, 'on');
end
linkaxes(findobj(h, 'Type', 'axes'), 'y');
legend(ax, names, 'Location', 'southeast');
exportgraphics(h, fullfile(fig_dir, 'fig7_forecast_skill.png'), 'Resolution', 150);

function [R, src] = load_run(data_dir, name)
  path = fullfile(data_dir, name);
  info = dir(path);
  assert(~isempty(info), 'Missing experiment: %s', path);
  S = load(path, 'results');
  R = S.results;
  src = struct('path', path, 'bytes', info.bytes, 'modified', info.date);
end

function out = forecast_rmse(R, fs, ids, forecast_days, x0, rhs_at)
% Free-forecast RMSE at saved truth times; x0 = [] starts from the saved truth.
% As in compute_forecasts.m, a non-finite start makes the mean at that lead NaN.
  MODEL = R.MODEL;
  step = round(R.OBS.obs_freq / MODEL.mdl_dt);
  n_fine = round(forecast_days * 24 * MODEL.mdl_1h / MODEL.mdl_dt);
  eval_step = 1:step:(n_fine + 1);
  out.lead_days = ((eval_step - 1) * MODEL.mdl_dt / (24 * MODEL.mdl_1h)).';
  out.name = 'Analysis initialization';
  if isempty(x0)
    out.name = 'Perfect initialization';
  end
  out.rmse = nan(numel(eval_step), numel(ids));
  for i = 1:numel(ids)
    t0 = fs.truth_idx(ids(i));
    col0 = (t0 - 1) / step + 1;
    truth_win = R.truth(:, col0:(col0 + n_fine / step));
    x_init = truth_win(:, 1);
    if ~isempty(x0)
      x_init = x0(:, i);
    end
    traj = integrate_model_trajectory(rhs_at(i), x_init, (t0 - 1) * MODEL.mdl_dt, ...
        MODEL.mdl_dt, n_fine + 1);
    state = traj(:, eval_step);
    valid = all(isfinite(state), 1);
    err = state(:, valid) - truth_win(:, valid);
    out.rmse(valid, i) = sqrt(mean(err.^2, 1)).';
  end
  out.diverged = ~all(isfinite(out.rmse), 1);
  out.mean_rmse = nan(numel(eval_step), 1);
  finite = all(isfinite(out.rmse), 2);
  out.mean_rmse(finite) = mean(out.rmse(finite, :), 2);
end

function save_redraw(out_dir, name, fig)
  path = fullfile(out_dir, name);
  assert(contains(name, '_dape_'), 'DA + PE products must not reuse existing MAT names.');
  save(path, 'fig');
  loaded = load(path, 'fig');
  assert(isequaln(loaded.fig, fig), 'MAT round-trip mismatch: %s', name);
  fprintf('Saved %s\n', path);
end
