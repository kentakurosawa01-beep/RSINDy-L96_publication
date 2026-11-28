clear all; close all;

% COMPUTE_MISSING_DYNAMICS_DAPE  Add DA + PE (the constant c) to the Case C
% missing-dynamics evaluation at the sample times of missing_dynamics_C.mat,
% then draw Fig. 6.
% Input: results/experiments and results/analysis (read only).
% Output: results/analysis/missing_dynamics_dape_C.mat; results/figures/fig6_*.png.

repo_dir = fileparts(fileparts(mfilename('fullpath')));
data_dir = fullfile(repo_dir, 'results', 'experiments');
out_dir = fullfile(repo_dir, 'results', 'analysis');
fig_dir = fullfile(repo_dir, 'results', 'figures');
if ~isfolder(fig_dir), mkdir(fig_dir); end
D = load(fullfile(out_dir, 'missing_dynamics_C.mat'), 'fig');
ref = D.fig;
source = fullfile(data_dir, 'ens40_dape_ey05_hcC.mat');
S = load(source, 'results');
R = S.results;
assert(strcmp(R.MODEL.hidden_case, 'C') && R.MODEL.mdl_FF == 8 ...
    && R.SINDY.use_constant_pe && R.SINDY.use_parameter_estimation ...
    && ~R.SINDY.use_outerloop, 'Expected Case C constant-PE run.');
fs = R.forecast_snapshots;
assert(isequal(string(fs.feature_names(:)), "1"), 'Expected only a constant term.');
[found, ids] = ismember(ref.cycle, fs.cycle);
assert(all(found), 'Missing reference snapshots.');
assert(max(abs(fs.time(ids)/(24*R.MODEL.mdl_1h)-ref.time_days)) < 1e-9, ...
    'Snapshot times differ.');
addpath(fullfile(repo_dir, 'core'));
g_hat = zeros(size(ref.g_true));
for k = 1:numel(ids)
  theta = full(fs.theta_full{ids(k)});
  assert(isequal(size(theta), [R.MODEL.mdl_Nx, 1]) ...
      && all(theta == theta(1)) && all(isfinite(theta)), 'Invalid shared c.');
  x = R.truth(:, ref.cycle(k));
  t = fs.time(ids(k));
  gt = lorenz96(x, 8, t, 'C') - lorenz96(x, 8, t);
  assert(max(abs(gt-ref.g_true(:, k))) < 1e-10, 'Reference truth differs.');
  g_hat(:, k) = theta;
end
fig = struct();
fig.labels = {'DA + PE'};
fig.colors = [238, 187, 0]/255;
fig.cycle = ref.cycle;
fig.time_days = ref.time_days;
fig.valid = ref.valid;
fig.g_hat = g_hat;
err = g_hat(ref.valid) - ref.g_true(ref.valid);
gt = ref.g_true(ref.valid);
fig.rmse = sqrt(mean(err.^2));
fig.r2 = 1-sum(err.^2)/sum((gt-mean(gt)).^2);
fig.meta.source = source;
fig.meta.definition = 'Shared analysis-mean c at the original Fig. 6 snapshots; original valid mask and metrics.';
save(fullfile(out_dir, 'missing_dynamics_dape_C.mat'), 'fig');
fprintf('DA + PE: %d samples, RMSE %.6f, R2 %.6f\n', nnz(fig.valid), fig.rmse, fig.r2);

%% Fig. 6: true vs estimated model-error tendency on the saved truth (Case C).
% 20000 random samples are drawn; RMSE and R^2 use all valid samples.
assert(isequal(ref.labels, {'Conventional DA', 'SINDy', 'SINDy + PE', 'SINDy + PE + OL'}), ...
    'Unexpected Fig. 6 data.');
names = {'DA', 'DA + PE', 'DA + RSINDy', 'DA + RSINDy + CE', 'DA + RSINDy + CE + OL'};
g_hat_all = cat(3, ref.g_hat(:, :, 1), fig.g_hat, ref.g_hat(:, :, 2:4));
rmse_all = [ref.rmse(1), fig.rmse, ref.rmse(2:4)];
r2_all = [ref.r2(1), fig.r2, ref.r2(2:4)];
gt = ref.g_true(ref.valid);
rng(0);
pick = randperm(numel(gt), min(20000, numel(gt)));
h = figure('Position', [100 100 800 700]);
ax = axes(h);
hold(ax, 'on');
for e = 1:numel(names)
  ge = g_hat_all(:, :, e);
  ge = ge(ref.valid);
  scatter(ax, gt(pick), ge(pick), 4, 'filled', ...
      'DisplayName', sprintf('%s (RMSE %.2f, R^2 %.2f)', names{e}, rmse_all(e), r2_all(e)));
end
plot(ax, [-100 100], [-100 100], 'k--', 'HandleVisibility', 'off');
axis(ax, 'equal');
xlim(ax, [-100 100]);
ylim(ax, [-100 100]);
xlabel(ax, ref.x_label);
ylabel(ax, ref.y_label);
title(ax, 'Case C: missing dynamics (axes limited to \pm100)');
legend(ax, 'Location', 'southeast');
grid(ax, 'on');
exportgraphics(h, fullfile(fig_dir, 'fig6_missing_dynamics.png'), 'Resolution', 150);
