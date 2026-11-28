function sindy_terms = parse_sindy_features(features, Nx)
% Convert PySINDy-style feature strings (already renamed to MATLAB 1-based
% indices, e.g. '1', 'x1', 'x3^2 x4') into a numeric struct array used by
% eval_sindy_correction_fast.
%
% Each element has:
%   indices : 1xM int  variable indices (1-based)
%   powers  : 1xM int  matching exponents
% The constant term '1' maps to empty indices / powers.
Nf = numel(features);
sindy_terms(Nf) = struct('indices', [], 'powers', []);
for j = 1:Nf
  s = strtrim(char(features(j)));
  if isempty(s) || strcmp(s, '1')
    sindy_terms(j).indices = zeros(1,0);
    sindy_terms(j).powers  = zeros(1,0);
    continue;
  end
  tokens = strsplit(s);
  idx_list = zeros(1, numel(tokens));
  pow_list = zeros(1, numel(tokens));
  nterm = 0;
  for k = 1:numel(tokens)
    tk = tokens{k};
    if isempty(tk) || strcmp(tk, '1')
      continue;
    end
    caret = strfind(tk, '^');
    if isempty(caret)
      idx_str = tk(2:end);
      pow_str = '1';
    else
      idx_str = tk(2:caret(1)-1);
      pow_str = tk(caret(1)+1:end);
    end
    if isempty(idx_str) || tk(1) ~= 'x' || ...
      isempty(regexp(idx_str, '^\d+$', 'once')) || ...
      isempty(regexp(pow_str, '^\d+$', 'once'))
      error('parse_sindy_features: unsupported feature token "%s" in "%s"', tk, s);
    end
    idx = str2double(idx_str);
    pow = str2double(pow_str);
    if idx < 1 || idx > Nx
      error('parse_sindy_features: index %d out of range (Nx = %d) in "%s"', ...
            idx, Nx, s);
    end
    nterm = nterm + 1;
    idx_list(nterm) = idx;
    pow_list(nterm) = pow;
  end
  sindy_terms(j).indices = idx_list(1:nterm);
  sindy_terms(j).powers  = pow_list(1:nterm);
end
end
