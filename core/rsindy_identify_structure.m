function [coeffs_new, features, residual, term_info] = rsindy_identify_structure(traj_ref, traj_mdl, sindy_cfg)
%RSINDY_IDENTIFY_STRUCTURE  RSINDy identification of the missing dynamics.
%   traj_ref, traj_mdl: (Nx, Nwindow) reference states and the model
%   trajectory from the same start, on consecutive steps of mdl_dt.
%   The residual r = dx_ref/dt - f_model(x_ref) (central differences) is
%   regressed per grid point on a local polynomial library by PySINDy
%   (run_sindy_residual.py). Relative terms selected on at least
%   common_selection_rate of the grid points are kept with their mean
%   coefficient and copied to every grid point (homogeneous correction).
%   coeffs_new: (Nx, Nfeatures); features: MATLAB 1-based feature names;
%   term_info: one record per relative term, adopted or not.

if ~isequal(size(traj_ref), size(traj_mdl))
  error('rsindy_identify_structure: traj_ref and traj_mdl must have the same size.');
end
Nwindow = size(traj_ref, 2);
if Nwindow < 3
  error('rsindy_identify_structure: trajectory window too short (need >= 3 steps, got %d).', Nwindow);
end
Nx = size(traj_ref, 1);
dxdt_ref = (traj_ref(:, 3:end) - traj_ref(:, 1:end-2)) / (2 * sindy_cfg.mdl_dt);
state = traj_ref(:, 2:end-1);
t_vec = ((sindy_cfg.t_index_start - 1):(sindy_cfg.t_index_start + Nwindow - 2)) * sindy_cfg.mdl_dt;
t_trimmed = t_vec(2:end-1);
Nt = size(state, 2);
dxdt_mdl = zeros(Nx, Nt);
for t = 1:Nt
  dxdt_mdl(:, t) = sindy_cfg.model_rhs(state(:, t), t_trimmed(t));
end
residual = dxdt_ref - dxdt_mdl;

[coeffs_new, features] = run_sindy(residual, state, sindy_cfg);
[coeffs_new, term_info] = extract_common_sindy( ...
    coeffs_new, features, sindy_cfg.common_selection_rate);
end

function [coeffs_new, features] = run_sindy(residual, state, cfg)
Nt = size(residual, 2);
fprintf('SINDy training window: steps %d:%d (%d trimmed steps)\n', ...
        cfg.t_index_start, cfg.t_index_start + Nt + 1, Nt);

input_x_obs        = state';
input_residual     = residual';
input_threshold    = cfg.sindy_threshold;
input_alpha        = cfg.sindy_alpha;
if ~(isfinite(input_threshold) && input_threshold >= 0)
  error('rsindy_identify_structure: sindy_threshold must be finite and non-negative (got %g).', ...
        input_threshold);
end
if ~(isfinite(input_alpha) && input_alpha >= 0)
  error('rsindy_identify_structure: sindy_alpha must be finite and non-negative (got %g).', ...
        input_alpha);
end
input_local_radius = cfg.local_radius;
input_poly_degree  = cfg.poly_degree;

% Unique file names, so that concurrent MATLAB jobs never share SINDy I/O.
tmp_tag  = sprintf('%d_%s', feature('getpid'), char(java.util.UUID.randomUUID.toString));
in_file  = fullfile(tempdir, sprintf('sindy_input_%s.mat', tmp_tag));
out_file = fullfile(tempdir, sprintf('sindy_correction_%s.mat', tmp_tag));
cleanupObj = onCleanup(@() delete_if_exists({in_file, out_file}));

save(in_file, 'input_x_obs', 'input_residual', ...
     'input_threshold', 'input_alpha', ...
     'input_local_radius', 'input_poly_degree');

% Only the interpreter named by RSINDY_PYTHON (default: python3) is used;
% there is deliberately no fallback to another environment.
python_cmd = getenv('RSINDY_PYTHON');
if isempty(python_cmd)
  python_cmd = 'python3';
end
python_script = fullfile(fileparts(mfilename('fullpath')), 'run_sindy_residual.py');
status = system(sprintf('"%s" "%s" "%s" "%s"', ...
                        python_cmd, python_script, in_file, out_file));
if status ~= 0
  error('rsindy_identify_structure:pythonFailed', ...
        'PySINDy failed with RSINDY_PYTHON="%s" (exit status %d). See requirements.txt.', ...
        python_cmd, status);
end

S = load(out_file);
coeffs_new = S.coeffs;
features = string(S.features);
% PySINDy names are 0-based (x0 ...); MATLAB names are 1-based (x1 ...).
for j = 1:length(features)
  features(j) = regexprep(features(j), 'x(\d+)', 'x${num2str(str2double($1)+1)}');
end
end

function delete_if_exists(paths)
for k = 1:numel(paths)
  if exist(paths{k}, 'file')
    delete(paths{k});
  end
end
end

function [coeffs_common, term_info] = extract_common_sindy(coeffs, features, min_selection_rate)
% Group nonzero local terms by their periodic offsets from the grid point.
% A term selected on at least min_selection_rate of the grids is adopted:
% its signed coefficients are averaged over the selecting grids only, and
% the mean is copied to all grids.

coeffs = validate_coeffs(coeffs);
features = validate_features(features, size(coeffs, 2));
validate_rate(min_selection_rate);

Nx = size(coeffs, 1);
Nfeatures = size(coeffs, 2);
sindy_terms = parse_sindy_features(features, Nx);
col_of_key = feature_column_map(sindy_terms);
groups = group_relative_terms(coeffs, sindy_terms, Nx, Nfeatures);

coeffs_common = zeros(Nx, Nfeatures);
keys = sort(groups.keys);
n_groups = numel(keys);
term_info = repmat(term_template(), n_groups, 1);
for k = 1:n_groups
  rec = groups(keys{k});
  n_selected = rec.n;
  rate = n_selected / Nx;
  selected_coeffs = rec.coeffs(1:n_selected);
  coeff_mean = sum(selected_coeffs) / n_selected;
  adopted = rate >= min_selection_rate;

  term_info(k).relative_key = keys{k};
  term_info(k).offsets = rec.offsets;
  term_info(k).powers = rec.powers;
  term_info(k).n_selected = n_selected;
  term_info(k).selection_rate = rate;
  term_info(k).coeff_mean = coeff_mean;
  term_info(k).adopted = adopted;

  if ~adopted
    continue;
  end
  coeffs_common = expand_common_term( ...
      coeffs_common, rec, coeff_mean, col_of_key, Nx, keys{k});
end
end

function coeffs = validate_coeffs(coeffs)
if ~isnumeric(coeffs) || ~ismatrix(coeffs) || isempty(coeffs)
  error(['extract_common_sindy: coeffs must be a non-empty ', ...
         'Nx-by-Nfeatures matrix.']);
end
if ~isfloat(coeffs)
  coeffs = double(coeffs);
end
if any(~isfinite(coeffs(:)))
  error('extract_common_sindy: coeffs must be finite.');
end
end

function features = validate_features(features, nfeatures)
features = string(features(:)).';
if numel(features) ~= nfeatures
  error(['extract_common_sindy: features must have one name per ', ...
         'column (got %d, expected %d).'], numel(features), nfeatures);
end
end

function validate_rate(rate)
if ~(isscalar(rate) && isnumeric(rate) && isfinite(rate) && rate >= 0 && rate <= 1)
  error(['extract_common_sindy: min_selection_rate must be a ', ...
         'finite scalar in [0, 1].']);
end
end

function col_of_key = feature_column_map(sindy_terms)
col_of_key = containers.Map('KeyType', 'char', 'ValueType', 'double');
for j = 1:numel(sindy_terms)
  key = monomial_key(sindy_terms(j).indices, sindy_terms(j).powers);
  if isKey(col_of_key, key)
    error(['extract_common_sindy: duplicate feature column ', ...
           'for "%s".'], key);
  end
  col_of_key(key) = j;
end
end

function groups = group_relative_terms(coeffs, sindy_terms, Nx, Nfeatures)
groups = containers.Map('KeyType', 'char', 'ValueType', 'any');
for i = 1:Nx
  for j = 1:Nfeatures
    c = coeffs(i, j);
    if c == 0
      continue;
    end
    [offsets, powers] = relative_monomial( ...
        sindy_terms(j).indices, sindy_terms(j).powers, i, Nx);
    key = monomial_key(offsets, powers);
    if isKey(groups, key)
      rec = groups(key);
      if any(rec.grids(1:rec.n) == i)
        error(['extract_common_sindy: grid %d has two features ', ...
               'for relative term "%s".'], i, key);
      end
    else
      rec = struct( ...
          'grids', zeros(1, Nx), ...
          'coeffs', zeros(1, Nx), ...
          'n', 0, ...
          'offsets', offsets, ...
          'powers', powers);
    end
    rec.n = rec.n + 1;
    rec.grids(rec.n) = i;
    rec.coeffs(rec.n) = c;
    groups(key) = rec;
  end
end
end

function coeffs_common = expand_common_term( ...
    coeffs_common, rec, coeff_mean, col_of_key, Nx, relative_key)
for i = 1:Nx
  abs_idx = mod((i - 1) + rec.offsets, Nx) + 1;
  abs_key = monomial_key(abs_idx, rec.powers);
  if ~isKey(col_of_key, abs_key)
    error(['extract_common_sindy: feature library has no column ', ...
           'for relative term "%s" at grid %d.'], relative_key, i);
  end
  col = col_of_key(abs_key);
  if coeffs_common(i, col) ~= 0
    error(['extract_common_sindy: common terms collide at ', ...
           'grid %d, feature column %d.'], i, col);
  end
  coeffs_common(i, col) = coeff_mean;
end
end

function [offsets, powers] = relative_monomial(indices, powers_in, i, Nx)
offsets_raw = mod(double(indices) - i, Nx);
[offsets, powers] = canonicalize(offsets_raw, powers_in);
end

function key = monomial_key(idx_in, pow_in)
[idx_c, pow_c] = canonicalize(idx_in, pow_in);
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
% Sort indices and merge repeated ones (x_i x_i -> x_i^2).
idx_in = double(idx_in(:));
pow_in = double(pow_in(:));
if numel(idx_in) ~= numel(pow_in)
  error('extract_common_sindy: index/power length mismatch.');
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

function s = term_template()
s = struct( ...
    'relative_key', '', ...
    'offsets', zeros(1, 0), ...
    'powers', zeros(1, 0), ...
    'n_selected', 0, ...
    'selection_rate', 0, ...
    'coeff_mean', 0, ...
    'adopted', false);
end
