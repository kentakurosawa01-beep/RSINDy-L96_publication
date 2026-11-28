clear all; close all;

% COMPUTE_FORECAST_STATISTICS_DAPE  Add DA + PE to the late-lead forecast
% statistics (Fig. 8) and the Case C spectral error (Fig. 9), then draw both.
% Forecasts start from the saved truth ("Baseline" in Figs. 7-9).
% Input: results/experiments and results/analysis (files of compute_forecasts.m,
%   compute_dape.m, read only).
% Output: results/analysis/forecast_statistics_dape_{A,B,C}.mat,
%   spectral_error_dape_C.mat; results/figures/fig8_*.png, fig9_*.png.

repo_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo_dir, 'core'));
data_dir = fullfile(repo_dir, 'results', 'experiments');
out_dir = fullfile(repo_dir, 'results', 'analysis');
fig_dir = fullfile(repo_dir, 'results', 'figures');
if ~isfolder(fig_dir), mkdir(fig_dir); end
for case_name = {'A', 'B', 'C'}
  tag = case_name{1};
  D = load(fullfile(out_dir, sprintf('forecast_statistics_%s.mat', tag)));
  ref = D.fig;
  K = load(fullfile(out_dir, sprintf('forecast_skill_dape_%s.mat', tag)));
  skill = K.fig;
  source = fullfile(data_dir, sprintf('ens40_dape_ey05_hc%s.mat', tag));
  S = load(source, 'results');
  R = S.results;
  assert(strcmp(R.MODEL.hidden_case, tag) && R.MODEL.mdl_FF == 8 ...
      && R.SINDY.use_constant_pe, 'Unexpected experiment.');
  assert(isequal(ref.start_days, skill.start_days), 'Forecast starts differ.');
  fs = R.forecast_snapshots;
  ids = skill.snap_ids;
  model_day = 24*R.MODEL.mdl_1h;
  assert(max(abs(fs.time(ids)/model_day-ref.start_days)) < 1e-9, 'Snapshot times differ.');
  step = round(R.OBS.obs_freq/R.MODEL.mdl_dt);
  n_fine = round(skill.forecast_days*model_day/R.MODEL.mdl_dt);
  eval_step = 1:step:n_fine+1;
  leads = ((eval_step-1)*R.MODEL.mdl_dt/model_day).';
  keep = leads >= ref.late_lead_days(1)-1e-8 & leads <= ref.late_lead_days(2)+1e-8;
  assert(max(abs(leads(keep)-ref.lead_days(:))) < 1e-9, 'Late lead grid differs.');
  state = zeros(R.MODEL.mdl_Nx, nnz(keep), numel(ids));
  truth = state;
  rmse = zeros(numel(leads), numel(ids));
  terms = parse_sindy_features(fs.feature_names, R.MODEL.mdl_Nx);
  for s = 1:numel(ids)
    id = ids(s);
    theta = full(fs.theta_full{id});
    rhs = @(x,t) lorenz96(x, R.MODEL.mdl_FF, t, 'X', theta, terms);
    col0 = (fs.truth_idx(id)-1)/step+1;
    target = R.truth(:, col0:col0+n_fine/step);
    traj = integrate_model_trajectory(rhs, target(:, 1), fs.time(id), ...
        R.MODEL.mdl_dt, n_fine+1);
    pred = traj(:, eval_step);
    assert(isequal(pred(:, 1), target(:, 1)), 'Initial state is not the saved truth.');
    rmse(:, s) = sqrt(mean((pred-target).^2, 1)).';
    state(:, :, s) = pred(:, keep);
    truth(:, :, s) = target(:, keep);
  end
  assert(all(isfinite(state), 'all'), 'Non-finite forecast values.');
  assert(all(rmse(1, :) == 0), 'Truth-initialized 0-day RMSE is not zero.');
  mismatch = max(abs(rmse-skill.panels(1).rmse), [], 'all');
  assert(mismatch < 1e-8, 'Forecasts differ from saved Perfect initialization RMSE.');
  % Verify the reducer against the saved truth statistics before adding PE.
  truth_stats = reduce_series(truth, 'Saved truth', ref);
  original = ref.series(strcmp({ref.series.name}, 'Saved truth'));
  pdf_diff = max(abs(truth_stats.pdf-original.pdf));
  rho_diff = max(abs(truth_stats.temporal_rho-original.temporal_rho));
  assert(pdf_diff < 1e-10 && rho_diff < 1e-10, 'Truth statistics do not reproduce reference.');
  fig = struct();
  fig.series = reduce_series(state, 'DA + PE', ref);
  fig.series.color = [238, 187, 0]/255;
  fig.start_days = ref.start_days;
  fig.lead_days = ref.lead_days;
  fig.late_lead_days = ref.late_lead_days;
  fig.bin_edges = ref.bin_edges;
  fig.temporal_lag_days = ref.temporal_lag_days;
  fig.meta.source = source;
  fig.meta.definition = 'Saved-truth (nature run) initialization; fixed c per start; original Fig. 8 bins and within-start temporal covariance with pooled mean.';
  fig.checks = struct('forecast_rmse_max_abs', mismatch, ...
      'truth_pdf_max_abs', pdf_diff, 'truth_temporal_rho_max_abs', rho_diff);
  save(fullfile(out_dir, sprintf('forecast_statistics_dape_%s.mat', tag)), 'fig');
  if strcmp(tag, 'C')
    save_spectral_dape(out_dir, state, truth, ref, fig);
  end
  fprintf('Case %s: %d samples, PDF integral %.12f; verification errors %.3g / %.3g / %.3g\n', ...
      tag, numel(state), fig.series.pdf_integral, mismatch, pdf_diff, rho_diff);
end

%% Fig. 8: statistics of truth-initialized forecasts at late leads
cases = {'A', 'B', 'C'};
source = {'Saved truth', 'Conventional DA', 'DA + PE', 'SINDy', 'SINDy + PE', 'SINDy + PE + OL'};
names = {'Truth', 'Baseline', 'Baseline + PE', 'Baseline + RSINDy', 'Baseline + RSINDy + CE', ...
         'Baseline + RSINDy + CE + OL'};
h = figure('Position', [100 100 1400 800]);
tl = tiledlayout(h, 2, numel(cases));
for c = 1:numel(cases)
  D = load(fullfile(out_dir, sprintf('forecast_statistics_%s.mat', cases{c}))).fig;
  P = load(fullfile(out_dir, sprintf('forecast_statistics_dape_%s.mat', cases{c}))).fig;
  series = [D.series(:); P.series(:)];
  series = series([series.valid]);
  [known, order] = ismember(source, {series.name});
  assert(all(known), 'Unexpected Fig. 8 data.');
  series = series(order);
  styles = [{'k--'}, repmat({'-'}, 1, numel(series) - 1)];
  ax_pdf = nexttile(tl, c);
  ax_rho = nexttile(tl, numel(cases) + c);
  hold([ax_pdf, ax_rho], 'on');
  for i = 1:numel(series)
    plot(ax_pdf, D.bin_centers, series(i).pdf, styles{i});
    plot(ax_rho, D.temporal_lag_days, series(i).temporal_rho, styles{i});
  end
  xlim(ax_pdf, [-23 24]);
  xlim(ax_rho, [0 D.temporal_max_lag_days]);
  xlabel(ax_pdf, 'State value');
  ylabel(ax_pdf, 'Probability density');
  xlabel(ax_rho, 'Time lag (days)');
  ylabel(ax_rho, 'Temporal autocorrelation');
  title(ax_pdf, sprintf('Case %s', cases{c}));
  title(ax_rho, sprintf('Case %s', cases{c}));
  grid([ax_pdf, ax_rho], 'on');
end
title(tl, sprintf('Forecast statistics at leads %g-%g days (perfect initialization)', D.late_lead_days));
legend(ax_rho, names, 'Location', 'northeast');
exportgraphics(h, fullfile(fig_dir, 'fig8_forecast_statistics.png'), 'Resolution', 150);

%% Fig. 9: Case C spatial power spectrum and MSE decomposition, leads 20-30 days
S = load(fullfile(out_dir, 'spectral_error_C.mat')).fig;
P = load(fullfile(out_dir, 'spectral_error_dape_C.mat')).fig;
assert(isequal(S.labels, {'DA', 'DA + RSINDy', 'DA + RSINDy + PE', 'DA + RSINDy + PE + OL'}) ...
    && isequal(P.k, S.k), 'Unexpected Fig. 9 data.');
order = [1, 5, 2, 3, 4];
E = [S.main.E, P.main.E];
parts = {'var_t', 'var_f', 'B', 'C'};
mse_parts = zeros(5, numel(parts));
for p = 1:numel(parts)
  v = [S.main.avg.(parts{p}), P.main.avg.(parts{p})];
  mse_parts(:, p) = v(order);
end
h = figure('Position', [100 100 900 900]);
tl = tiledlayout(h, 2, 1);
title(tl, 'Case C: forecast leads 20-30 days (perfect initialization)');
ax = nexttile(tl);
semilogy(ax, S.k, S.main.E_truth, 'k--o', S.k, E(:, order), '-o');
legend(ax, [{'Truth'}, names(2:end)], 'Location', 'southwest');
xlim(ax, [1 S.k(end)]);
xlabel(ax, 'Wavenumber k');
ylabel(ax, 'Power spectrum E(k)');
title(ax, 'Spatial power spectrum');
grid(ax, 'on');
ax = nexttile(tl);
bar(ax, mse_parts, 'stacked');
set(ax, 'XTickLabel', names(2:end));
ylabel(ax, 'MSE components');
title(ax, 'MSE decomposition (MSE = \sigma_t^2 + \sigma_f^2 + B + C)');
legend(ax, {'\sigma_t^2', '\sigma_f^2', 'B = (\mu_f - \mu_t)^2', 'C = -2 Cov(f,t)'}, ...
    'Location', 'northwest');
grid(ax, 'on');
exportgraphics(h, fullfile(fig_dir, 'fig9_spectral_error.png'), 'Resolution', 150);

function save_spectral_dape(out_dir, state, truth, stats_ref, stats)
% Fig. 9 uses per-lead moments pooled over starts and grid points, then
% averages over leads. The spectrum removes each snapshot's spatial mean.
D = load(fullfile(out_dir, 'spectral_error_C.mat'));
ref = D.fig;
assert(isequal(ref.start_days, stats_ref.start_days) ...
    && max(abs(ref.lead_days(:)-stats_ref.lead_days(:))) < 1e-9, 'Spectral evaluation grid differs.');
[E, residual] = spectrum(state);
[E_truth, truth_residual] = spectrum(truth);
assert(max(abs(E_truth-ref.main.E_truth)) < 1e-10, 'Truth spectrum differs.');
n_lead = size(state, 2);
fields = {'var_t', 'var_f', 'B', 'C', 'mse'};
for j = 1:numel(fields)
  lead.(fields{j}) = zeros(n_lead, 1);
end
for l = 1:n_lead
  f = reshape(state(:, l, :), [], 1);
  t = reshape(truth(:, l, :), [], 1);
  df = f-mean(f);
  dt = t-mean(t);
  lead.var_t(l) = mean(dt.^2);
  lead.var_f(l) = mean(df.^2);
  lead.B(l) = (mean(f)-mean(t))^2;
  lead.C(l) = -2*mean(df.*dt);
  lead.mse(l) = mean((f-t).^2);
end
decomp_residual = max(abs(lead.var_t+lead.var_f+lead.B+lead.C-lead.mse)./lead.mse);
assert(decomp_residual < 1e-10 && max(residual, truth_residual) < 1e-10, ...
    'Spectrum or MSE identity failed.');
assert(max(abs(lead.var_t-ref.main.lead.var_t(:, 1))) < 1e-10, 'Truth variance differs.');
fig = struct();
fig.labels = {'DA + PE'};
fig.colors = [238, 187, 0]/255;
fig.k = ref.k;
fig.start_days = ref.start_days;
fig.lead_days = ref.lead_days;
fig.main.E = E;
fig.main.E_truth = E_truth;
fig.main.lead = lead;
for j = 1:numel(fields)
  fig.main.avg.(fields{j}) = mean(lead.(fields{j}));
end
fig.meta = stats.meta;
fig.meta.definition = 'Case C, same truth-initialized forecasts as Fig. 8; one-sided spatial spectrum without k=0; per-lead pooled MSE decomposition averaged over leads.';
fig.checks = stats.checks;
fig.checks.spectrum_relative_residual = residual;
fig.checks.decomposition_relative_residual = decomp_residual;
save(fullfile(out_dir, 'spectral_error_dape_C.mat'), 'fig');
fprintf('Fig. 9 DA + PE: spectrum residual %.3g, decomposition residual %.3g\n', residual, decomp_residual);
end

function [E, residual] = spectrum(x)
N = size(x, 1);
assert(mod(N, 2) == 0);
xp = x-mean(x, 1);
X = fft(xp, [], 1)/N;
P = abs(X(2:N/2+1, :, :)).^2;
P(1:end-1, :, :) = 2*P(1:end-1, :, :);
variance = mean(xp.^2, 1);
residual = max(abs(sum(P, 1)-variance)./variance, [], 'all');
E = mean(reshape(mean(P, 3), N/2, size(x, 2)), 2);
end

function out = reduce_series(state, name, ref)
% Same PDF and temporal-covariance definitions as compute_forecasts.m.
% Unused spatial diagnostics are left empty in this Fig. 8-only artifact.
out = ref.series(1);
fields = fieldnames(out);
for j = 1:numel(fields)
  out.(fields{j}) = [];
end
assert(all(isfinite(state), 'all'), 'Non-finite statistics input.');
out.name = name;
out.valid = true;
out.n_samples = numel(state);
out.n_finite = numel(state);
out.n_nonfinite = 0;
out.mean = mean(state(:));
out.std = std(state(:), 1);
out.line_style = '-';
out.pdf = histcounts(state(:), ref.bin_edges)./(numel(state)*diff(ref.bin_edges));
out.pdf_integral = sum(out.pdf.*diff(ref.bin_edges));
assert(abs(out.pdf_integral-1) < 1e-10, 'Forecast exceeds original histogram bins.');
[Nx, Nt, Ns] = size(state);
spacing = ref.lead_days(2)-ref.lead_days(1);
lags = round(ref.temporal_lag_days(:)/spacing);
assert(max(abs(lags*spacing-ref.temporal_lag_days(:))) < 1e-9 && max(lags) < Nt);
centered = state-out.mean;
out.temporal_pair_count = Nx*Ns*(Nt-lags);
out.temporal_covariance = zeros(size(lags));
for j = 1:numel(lags)
  k = lags(j);
  left = centered(:, 1:Nt-k, :);
  right = centered(:, 1+k:Nt, :);
  out.temporal_covariance(j) = sum(left(:).*right(:))/out.temporal_pair_count(j);
end
out.temporal_C0 = out.temporal_covariance(1);
assert(out.temporal_C0 > 0);
out.temporal_rho = out.temporal_covariance/out.temporal_C0;
out.temporal_defined = true;
out.temporal_lag_days = ref.temporal_lag_days;
out.lead_days = ref.lead_days;
end
