clear all; close all;

% COMPUTE_FORECAST_RMSE  Compare the DA-cycle forecast RMSE of four methods.
% Input: results/experiments. Output: results/analysis/forecast_rmse_{A,B,C}.mat
% (Fig. 3 data).
% This uses the saved forecast-ensemble-mean RMSE, not multi-day free forecasts.

%% Settings and paths
repo_dir = fileparts(fileparts(mfilename('fullpath')));
data_dir = fullfile(repo_dir, 'results', 'experiments');
out_dir = fullfile(repo_dir, 'results', 'analysis');
cases = {'A', 'B', 'C'};
burnin_days = 300;
labels = {'Conventional DA', 'SINDy', 'SINDy+PE', 'SINDy+PE+OL'};
configs = [0 0 0; 1 0 0; 1 1 0; 1 1 1];
file_stems = { ...
  'ens40_sindy0_pe0_ol0_olm999_olw999_pm999_cs999_ey05', ...
  'ens40_sindy1_pe0_ol0_olm999_olw999_pm012_cs020_ey05', ...
  'ens40_sindy1_pe1_ol0_olm999_olw999_pm012_cs020_ey05', ...
  'ens40_sindy1_pe1_ol1_olm001_olw001_pm012_cs020_ey05'};

for c = 1:numel(cases)
  target_case = cases{c};
  fig = struct();
  fig.meta.case = target_case;
  fig.meta.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');
  fig.meta.matlab_version = version;
  fig.meta.definition = [ ...
    'Saved results.rmse_forecast: spatial RMSE of the forecast ensemble mean ', ...
    'at each DA cycle. No smoothing. Mean RMSE is the arithmetic mean of ', ...
    'finite values at day >= burnin_days. All times are retained in the MAT.'];
  fig.meta.sources = struct('path', {}, 'bytes', {}, 'modified', {});
  fig.labels = labels;
  fig.colors = [0 0 0; 55 105 190; 230 159 0; 205 75 45] / 255;
  fig.y_label = 'Forecast RMSE';
  fig.burnin_days = burnin_days;
  fig.mean_rmse = nan(1, numel(labels));
  fig.n_nonfinite = zeros(1, numel(labels));
  fig.n_used = zeros(1, numel(labels));
  time_ref = [];

  %% Read and analyze the original experiments
  for k = 1:numel(labels)
    source_path = fullfile(data_dir, sprintf('%s_hc%s.mat', file_stems{k}, target_case));
    info = dir(source_path);
    assert(~isempty(info), 'Missing experiment: %s', source_path);
    fig.meta.sources(k) = struct('path', source_path, 'bytes', info.bytes, 'modified', info.date);
    S = load(source_path, 'results');
    R = S.results;
    assert(strcmpi(char(R.MODEL.hidden_case), target_case), 'Wrong case in %s.', source_path);
    actual = logical([R.SINDY.use_sindy, R.SINDY.use_parameter_estimation, R.SINDY.use_outerloop]);
    assert(isequal(actual, logical(configs(k, :))), 'Wrong method in %s.', source_path);
    time_days = R.time(:).' / (24 * R.MODEL.mdl_1h);
    series = R.rmse_forecast(:).';
    assert(~isempty(series) && numel(series) == numel(time_days), 'RMSE/time size mismatch.');
    assert(all(isfinite(time_days)) && all(diff(time_days) > 0), 'Invalid time axis.');
    assert(all(series(isfinite(series)) >= 0), 'Negative RMSE.');
    if isempty(time_ref)
      time_ref = time_days;
      fig.rmse = nan(numel(labels), numel(time_days));
    else
      assert(numel(time_ref) == numel(time_days) && max(abs(time_ref-time_days)) < 1e-9, ...
          'Time axes differ between methods in Case %s.', target_case);
    end
    use = time_days >= burnin_days & isfinite(series);
    assert(any(use), 'No finite RMSE after burn-in in %s.', source_path);
    fig.rmse(k, :) = series;
    fig.mean_rmse(k) = mean(series(use));
    fig.n_used(k) = nnz(use);
    fig.n_nonfinite(k) = nnz(~isfinite(series));
    if fig.n_nonfinite(k) > 0
      warning('%s contains %d nonfinite RMSE values.', source_path, fig.n_nonfinite(k));
    end
    fprintf('Case %s | %-16s | mean RMSE %.6f | %d samples after day %g\n', ...
        target_case, labels{k}, fig.mean_rmse(k), fig.n_used(k), burnin_days);
  end
  fig.time_days = time_ref;
  fig.x_lim = [burnin_days, time_ref(end)];
  assert(fig.x_lim(2) > fig.x_lim(1), 'No interval after burn-in.');

  %% Export the arrays
  if ~isfolder(out_dir), mkdir(out_dir); end
  mat_path = fullfile(out_dir, sprintf('forecast_rmse_%s.mat', target_case));
  save(mat_path, 'fig');
  check = load(mat_path, 'fig');
  assert(isequaln(check.fig, fig), 'MAT round-trip mismatch.');
  fprintf('Saved %s\n', mat_path);
end
