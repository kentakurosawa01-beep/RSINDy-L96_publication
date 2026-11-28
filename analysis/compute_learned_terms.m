clear all; close all;

% COMPUTE_LEARNED_TERMS  Analyze learned-term contributions and coefficients.
% Input: results/experiments (RSINDy + CE + OL runs).
% Output: results/analysis/learned_terms_{A,B,C}.mat; draws Figs. 4 and 5.

%% Settings and paths
repo_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo_dir, 'core'));
data_dir = fullfile(repo_dir, 'results', 'experiments');
out_dir = fullfile(repo_dir, 'results', 'analysis');
fig_dir = fullfile(repo_dir, 'results', 'figures');
if ~isfolder(fig_dir), mkdir(fig_dir); end
cases = {'A', 'B', 'C'};
rank_burnin_days = 300;
period_days = 30;
top_count = 6;

for c = 1:numel(cases)
  target_case = cases{c};
  source_path = fullfile(data_dir, sprintf( ...
      'ens40_sindy1_pe1_ol1_olm001_olw001_pm012_cs020_ey05_hc%s.mat', target_case));
  info = dir(source_path);
  assert(~isempty(info), 'Missing experiment: %s', source_path);
  fprintf('Learned terms: reading Case %s\n', target_case);
  S = load(source_path, 'results');
  results = S.results;
  assert(strcmpi(char(results.MODEL.hidden_case), target_case), 'Wrong case in %s.', source_path);
  assert(all([results.SINDY.use_sindy, results.SINDY.use_parameter_estimation, ...
      results.SINDY.use_outerloop]), 'Expected SINDy+PE+OL in %s.', source_path);
  fig = struct();
  fig.meta.case = target_case;
  fig.meta.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');
  fig.meta.matlab_version = version;
  fig.meta.sources = struct('path', source_path, 'bytes', info.bytes, 'modified', info.date);
  fig.meta.definition = [ ...
      'Contributions are sum_i |theta_i(t) Phi_i(xa_mean(t))| / Nx, grouped by relative term. ', ...
      'Ranking uses mean contribution after rank_burnin_days. Shares use all snapshot ', ...
      'times in each half-open period [start,end); the last period includes the remaining samples. ', ...
      'Top terms plus Other terms are normalized by total period-mean contribution. ', ...
      'Spread is saved theta_std_mean. Signed estimated coefficients are spatial means ', ...
      'of theta_full snapshots; true coefficients are recovered from lorenz96.'];

  %% Analyze the original snapshots
  model_day = 24 * results.MODEL.mdl_1h;
  time_days = results.time(:).' / model_day;
  theta_std = results.theta_std_mean(:).';
  assert(numel(theta_std) == numel(time_days), 'Spread/time size mismatch.');
  assert(all(isfinite(time_days)) && all(diff(time_days) > 0), 'Invalid time axis.');
  ol_cycles = [results.outerloop_history.cycle];
  ol_days = time_days(ol_cycles);
  case_days = [];
  if strcmpi(char(results.MODEL.hidden_case), 'C')
    case_days = [270, 360, 810, 900, 1260, 1350];
  end
  if isempty(ol_cycles)
    error('Case %s SINDy+PE+OL file has no outer-loop history.', target_case);
  end
  snaps = results.forecast_snapshots;
  time_contrib = snaps.time(:).' / model_day;
  assert(numel(time_contrib) == size(snaps.xa_mean, 2), 'Snapshot time/state size mismatch.');
  assert(all(isfinite(time_contrib)) && all(diff(time_contrib) > 0), 'Invalid snapshot times.');
  assert(max(abs(time_days(snaps.cycle) - time_contrib)) < 1e-9, 'Snapshot/cycle time mismatch.');
  [contrib_ts, uniq_labels] = group_contrib_timeseries( ...
      snaps.theta_full, snaps.feature_names, snaps.xa_mean);
  rank_mask = time_contrib >= rank_burnin_days;
  if ~any(rank_mask)
    error('Case %s has no contribution samples after day %g.', target_case, rank_burnin_days);
  end
  rank_mean = mean(contrib_ts(:, rank_mask), 2);
  [~, global_order] = sort(rank_mean, 'descend');
  n_top = min(top_count, numel(uniq_labels));
  top_idx = global_order(1:n_top);
  x1 = time_days(end);
  period_edges = [0:period_days:x1, inf];
  if numel(period_edges) > 2 && period_edges(end - 1) >= x1
    period_edges(end - 1) = [];
  end
  n_periods = numel(period_edges) - 1;
  display_labels = [uniq_labels(top_idx); {'Other terms'}];
  Y_share = zeros(n_periods, numel(display_labels));
  tick_labels = cell(n_periods, 1);
  for p = 1:n_periods
    if isinf(period_edges(p + 1))
      tick_labels{p} = sprintf('P%d: %g--end', p, period_edges(p));
    else
      tick_labels{p} = sprintf('P%d: %g--%g d', p, period_edges(p), period_edges(p + 1));
    end
    mask = time_contrib >= period_edges(p) & time_contrib < period_edges(p + 1);
    assert(any(mask), 'Case %s period %d has no snapshots.', target_case, p);
    mean_c = mean(contrib_ts(:, mask), 2);
    total = sum(mean_c);
    if ~isfinite(total) || total <= 0
      error('Case %s period %d has no positive contribution.', target_case, p);
    end
    top_c = mean_c(top_idx);
    Y_share(p, :) = 100 * [top_c; max(0, total - sum(top_c))].' / total;
  end
  tick_step = max(1, ceil(n_periods / 12));
  tick_index = unique([1:tick_step:n_periods, n_periods]);
  palette = [0.00 0.45 0.70; 0.90 0.62 0.00; 0.00 0.62 0.45; 0.80 0.40 0.55; ...
      0.35 0.35 0.35; 0.80 0.47 0.15; 0.40 0.65 0.85; 0.60 0.40 0.70];
  other_color = [0.78 0.78 0.78];
  fig.x_lim = [0, x1];
  fig.guide_ol_days = ol_days(:).';
  fig.guide_case_days = case_days(:).';
  fig.guide_ol_color = [0.55 0.55 0.55];
  fig.guide_case_color = [0.35 0.35 0.35];
  fig.panel_a.time_days = time_contrib;
  fig.panel_a.values = contrib_ts(top_idx, :);
  fig.panel_a.labels = uniq_labels(top_idx);
  fig.panel_a.colors = palette(1:n_top, :);
  fig.panel_b.share = Y_share;
  fig.panel_b.labels = display_labels;
  fig.panel_b.colors = [palette(1:n_top, :); other_color];
  fig.panel_b.tick_index = tick_index;
  fig.panel_b.tick_labels = tick_labels(tick_index);
  fig.panel_c.time_days = time_days;
  fig.panel_c.spread = theta_std;
  fig.panel_c.color = [0 0 0];
  fig.coefficients = coefficient_series(results, snaps, model_day, target_case, palette);
  fprintf('Learned terms Case %s: %d periods, top term %s\n', ...
      target_case, n_periods, fig.panel_a.labels{1});
  assert(max(abs(sum(Y_share, 2) - 100)) < 1e-10, 'Contribution shares must sum to 100.');
  fig.period_days = period_days;
  fig.period_edges = period_edges;
  fig.ranking.burnin_days = rank_burnin_days;
  fig.ranking.labels = uniq_labels;
  fig.ranking.mean_contribution = rank_mean;
  fig.ranking.top_idx = top_idx;

  %% Export the arrays
  if ~isfolder(out_dir), mkdir(out_dir); end
  mat_path = fullfile(out_dir, sprintf('learned_terms_%s.mat', target_case));
  save(mat_path, 'fig');
  check = load(mat_path, 'fig');
  assert(isequaln(check.fig, fig), 'MAT round-trip mismatch.');
  fprintf('Saved %s\n', mat_path);
end

%% Fig. 4: share of each learned term in the correction, per 30-day period
h = figure('Position', [100 100 900 900]);
tl = tiledlayout(h, numel(cases), 1);
title(tl, 'Learned-term contribution share (DA + RSINDy + CE + OL)');
for c = 1:numel(cases)
  L = load(fullfile(out_dir, sprintf('learned_terms_%s.mat', cases{c}))).fig;
  labels = strrep(regexprep(L.panel_b.labels, '\s*\*\s*', ' '), 'x_i x_{i-1}', 'x_{i-1} x_i');
  ax = nexttile(tl);
  bar(ax, L.period_edges(1:end-1) + L.period_days/2, L.panel_b.share, 1, 'stacked');
  legend(ax, labels, 'Location', 'eastoutside');
  xlim(ax, L.x_lim); % The last period ends with the experiment.
  ylim(ax, [0 100]);
  xlabel(ax, 'Time (days)');
  ylabel(ax, 'Share (%)');
  title(ax, sprintf('Case %s', cases{c}));
end
exportgraphics(h, fullfile(fig_dir, 'fig4_learned_terms.png'), 'Resolution', 150);

%% Fig. 5: estimated (solid) and true (dashed) coefficients of the hidden terms
h = figure('Position', [100 100 900 900]);
tl = tiledlayout(h, numel(cases), 1);
title(tl, 'Estimated (solid) and true (dashed) coefficients');
for c = 1:numel(cases)
  L = load(fullfile(out_dir, sprintf('learned_terms_%s.mat', cases{c}))).fig;
  K = L.coefficients;
  labels = regexprep(K.labels, '\s*\*\s*', ' ');
  ax = nexttile(tl);
  hold(ax, 'on');
  colors = lines(numel(labels));
  for q = 1:numel(labels)
    plot(ax, K.time_days, K.estimated(q, :), '-', 'Color', colors(q, :), ...
        'DisplayName', [labels{q} ' (estimated)']);
  end
  for q = 1:numel(labels)
    plot(ax, K.time_days, K.truth(q, :), '--', 'Color', 0.5 * colors(q, :), 'LineWidth', 2, ...
        'DisplayName', [labels{q} ' (true)']);
  end
  if ~isempty(L.guide_case_days) % Case C transition days
    xline(ax, L.guide_case_days, ':', 'HandleVisibility', 'off');
  end
  legend(ax, 'Location', 'eastoutside');
  xlim(ax, L.x_lim);
  xlabel(ax, 'Time (days)');
  ylabel(ax, 'Signed coefficient');
  title(ax, sprintf('Case %s', cases{c}));
  grid(ax, 'on');
end
exportgraphics(h, fullfile(fig_dir, 'fig5_learned_coefficients.png'), 'Resolution', 150);

function coeff = coefficient_series(results, snaps, model_day, target_case, palette)
days = snaps.time(:).' / model_day;
Nx = size(snaps.xa_mean, 1);
terms = parse_sindy_features(snaps.feature_names, Nx);
pairs = [0 1; -1 0; -1 1];
labels = {'x_i x_{i+1}', 'x_{i-1} x_i', 'x_{i-1} x_{i+1}'};
if ~strcmp(target_case, 'C')
  pairs = pairs(1, :);
  labels = labels(1);
end
n_terms = size(pairs, 1);
estimated = zeros(n_terms, numel(days));
truth = zeros(n_terms, numel(days));
F = results.MODEL.mdl_FF;
for q = 1:n_terms
  entry_idx = zeros(Nx, 1);
  for i = 1:Nx
    desired = sort(mod(i - 1 + pairs(q, :), Nx) + 1);
    for j = 1:numel(terms)
      if numel(terms(j).indices) == 2 && all(terms(j).powers == 1) ...
          && isequal(sort(terms(j).indices(:).'), desired)
        entry_idx(i) = sub2ind([Nx, numel(terms)], i, j);
        break;
      end
    end
  end
  if any(entry_idx == 0)
    error('Snapshot library is missing Case %s term %s.', target_case, labels{q});
  end
  probe_i = 2;
  a = zeros(Nx, 1);
  b_probe = a;
  z = a;
  a(probe_i + pairs(q, 1)) = 1;
  b_probe(probe_i + pairs(q, 2)) = 1;
  for s = 1:numel(days)
    C = snaps.theta_full{s};
    estimated(q, s) = mean(full(C(entry_idx)));
    t_model = snaps.time(s);
    correction = @(x) lorenz96(x, F, t_model, target_case) - lorenz96(x, F, t_model, 'X');
    mixed = correction(a + b_probe) - correction(a) - correction(b_probe) + correction(z);
    truth(q, s) = mixed(probe_i);
  end
end
coeff.time_days = days;
coeff.estimated = estimated;
coeff.truth = truth;
coeff.labels = labels;
coeff.colors = palette(1:n_terms, :);
end

function [contrib_ts, uniq_labels] = group_contrib_timeseries(theta, feature_names, xa_mean)
% Spatially aggregated |theta * Phi| / Nx, grouped by relative term label.
% theta: 1 x Nt cell of (Nx, Nfeatures) coefficient snapshots.
% Non-finite coefficients are never treated as zero: any NaN/Inf errors out.
  if isempty(feature_names)
    error('feature_names is empty.');
  end
  if isempty(xa_mean)
    error('xa_mean is empty.');
  end

  Nx = size(xa_mean, 1);
  Nt = size(xa_mean, 2);
  Nfeatures_lib = numel(feature_names);
  sindy_terms_all = parse_sindy_features(feature_names, Nx);

  [labels_per_entry, phi_per_entry, coeff_series] = ...
      decode_full_library(theta, sindy_terms_all, xa_mean, Nx, Nt, Nfeatures_lib);

  n_entry = numel(labels_per_entry);
  if n_entry < 1
    error('No coefficient entries available for contribution evaluation.');
  end

  [uniq_labels, ~, grp_idx] = unique(labels_per_entry, 'stable');
  n_groups = numel(uniq_labels);
  contrib_ts = zeros(n_groups, Nt);

  for g = 1:n_groups
    e_set = find(grp_idx == g);
    for t = 1:Nt
      row_sum = 0;
      for ii = 1:numel(e_set)
        ee = e_set(ii);
        th = coeff_series(ee, t);
        ph = phi_per_entry{ee}(t);
        if ~isfinite(th) || ~isfinite(ph)
          error(['Non-finite theta or Phi at entry %d, time %d. ', ...
                 'Refusing to treat missing values as zero.'], ee, t);
        end
        row_sum = row_sum + abs(th * ph);
      end
      contrib_ts(g, t) = row_sum / Nx;
    end
  end
end

function [labels_per_entry, phi_per_entry, coeff_series] = ...
    decode_full_library(theta_full_cell, sindy_terms_all, xa_mean, ...
                        Nx, Nt, Nfeatures_lib)
  if ~iscell(theta_full_cell)
    error('Full-library mode expects theta as a cell array of Nx x Nfeatures matrices.');
  end
  if numel(theta_full_cell) ~= Nt
    error('theta cell length (%d) must equal xa_mean time length (%d).', ...
          numel(theta_full_cell), Nt);
  end

  % Union of nonzero (grid, feature) entries over time.
  entry_key = containers.Map('KeyType', 'char', 'ValueType', 'double');
  keys_in_order = {};
  for t = 1:Nt
    C = theta_full_cell{t};
    if isempty(C)
      error('theta_full{%d} is empty.', t);
    end
    if size(C, 1) ~= Nx || size(C, 2) ~= Nfeatures_lib
      error('theta_full{%d} has size %s, expected [%d %d].', ...
            t, mat2str(size(C)), Nx, Nfeatures_lib);
    end
    if any(isinf(C(:))) || any(isnan(full(C(:))))
      error(['theta_full{%d} contains NaN/Inf. ', ...
             'Refusing to treat non-finite coefficients as zero.'], t);
    end
    [ii, jj] = find(C);
    for m = 1:numel(ii)
      key = sprintf('%d_%d', ii(m), jj(m));
      if ~isKey(entry_key, key)
        entry_key(key) = numel(keys_in_order) + 1;
        keys_in_order{end + 1} = key; %#ok<AGROW>
      end
    end
  end

  n_entry = numel(keys_in_order);
  if n_entry < 1
    error('All theta_full snapshots are identically zero.');
  end

  grid_i_vec = zeros(n_entry, 1);
  feat_j_vec = zeros(n_entry, 1);
  for e = 1:n_entry
    parts = sscanf(keys_in_order{e}, '%d_%d');
    grid_i_vec(e) = parts(1);
    feat_j_vec(e) = parts(2);
  end

  [Phi_cache, parse_indices, parse_powers] = cache_feature_phi( ...
      unique(feat_j_vec(:)).', sindy_terms_all, xa_mean, Nx, Nt, Nfeatures_lib);

  labels_per_entry = cell(n_entry, 1);
  phi_per_entry = cell(n_entry, 1);
  coeff_series = zeros(n_entry, Nt);
  for e = 1:n_entry
    gi = grid_i_vec(e);
    fj = feat_j_vec(e);
    labels_per_entry{e} = relative_position_label( ...
        parse_indices{fj}, parse_powers{fj}, gi, Nx);
    phi_per_entry{e} = Phi_cache{fj};
    for t = 1:Nt
      coeff_series(e, t) = full(theta_full_cell{t}(gi, fj));
    end
  end
end

function [Phi_cache, parse_indices, parse_powers] = cache_feature_phi( ...
    feat_list, sindy_terms_all, xa_mean, Nx, Nt, Nfeatures_lib)
  Phi_cache = cell(Nfeatures_lib, 1);
  parse_indices = cell(Nfeatures_lib, 1);
  parse_powers = cell(Nfeatures_lib, 1);

  for jj = feat_list(:).'
    if jj < 1 || jj > Nfeatures_lib
      error('Feature index %d outside library range 1:%d.', jj, Nfeatures_lib);
    end
    idxs = sindy_terms_all(jj).indices;
    pows = sindy_terms_all(jj).powers;
    if ~isempty(idxs) && (min(idxs) < 1 || max(idxs) > Nx)
      error('Feature %d references state indices outside 1:%d.', jj, Nx);
    end
    phi_t = ones(1, Nt);
    for m = 1:numel(idxs)
      v = xa_mean(idxs(m), :);
      if any(~isfinite(v))
        error('xa_mean has non-finite values for feature %d (state %d).', ...
              jj, idxs(m));
      end
      if pows(m) == 1
        phi_t = phi_t .* v;
      else
        phi_t = phi_t .* v.^pows(m);
      end
    end
    parse_indices{jj} = idxs;
    parse_powers{jj} = pows;
    Phi_cache{jj} = phi_t;
  end
end

function s = relative_position_label(indices, powers, grid_i, Nx)
  if isempty(indices)
    s = '1';
    return;
  end
  half = floor(Nx / 2);
  offsets = mod(indices(:).' - grid_i + half, Nx) - half;
  [~, order] = sortrows([abs(offsets(:)), offsets(:)]);
  order = order(:).';
  offsets_s = offsets(order);
  powers_s = powers(order);
  parts = cell(1, numel(offsets_s));
  for k = 1:numel(offsets_s)
    d = offsets_s(k);
    p = powers_s(k);
    if d == 0
      base = 'x_i';
    elseif d > 0
      base = sprintf('x_{i+%d}', d);
    else
      base = sprintf('x_{i-%d}', -d);
    end
    if p == 1
      parts{k} = base;
    else
      parts{k} = sprintf('%s^%d', base, p);
    end
  end
  s = strjoin(parts, ' ');
end
