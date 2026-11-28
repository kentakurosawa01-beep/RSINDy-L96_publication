function g = eval_sindy_correction_fast(x, coeffs, sindy_terms)
% String-free evaluation of g(x) = coeffs * phi(x) using pre-parsed
% index/power arrays. Called inside RK4 -> must be fast.
Nf = numel(sindy_terms);
feat_vals = ones(Nf, 1);
for j = 1:Nf
  idxs = sindy_terms(j).indices;
  pows = sindy_terms(j).powers;
  v = 1.0;
  for m = 1:numel(idxs)
    v = v * (x(idxs(m))^pows(m));
  end
  feat_vals(j) = v;
end
g = coeffs * feat_vals;
end
