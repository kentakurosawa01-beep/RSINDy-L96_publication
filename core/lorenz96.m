function dx = lorenz96(x, F0, t, hidden_case, coeffs, sindy_terms)
%LORENZ96 Model tendency, with optional hidden physics or SINDy correction.
%   lorenz96(x, F0, t)                     Human model (no hidden physics).
%   lorenz96(x, F0, t, hidden_case)        Truth model ('X', 'A', 'B', or 'C').
%   lorenz96(x, F0, t, 'X', coeffs, terms) Human model + SINDy correction.
% A: constant single term; B: periodic single-term coefficient;
% C: constant first term, transient second term, and persistent neighbor-product term.
% Time t is in model units; t=0 starts evaluation and one day is 0.2 units.
if nargin < 4 || isempty(hidden_case)
    hidden_case = 'X';
end
hc = upper(char(hidden_case));
switch hc
  case 'X'
    % Human model without hidden physics.
  case 'A'
    weights = 0.2;
  case 'B'
    period = 180 * 0.2; % 180-day coefficient cycle, ranging from 0.1 to 0.3.
    weights = 0.2 + 0.1 * sin(2*pi*t / period);
  case 'C'
    onset = 270 * 0.2; % Second term rises from day 270 to day 360.
    decay_onset = 1260 * 0.2; % Second term decays from day 1260 to zero by day 1350.
    third_onset = 810 * 0.2; % Neighbor product rises from day 810 to 900, reaching 0.10 and persisting.
    duration = 90 * 0.2; % All transitions last 90 days.
    u = min(1, max(0, (t - onset) / duration));
    v = min(1, max(0, (t - decay_onset) / duration));
    w = min(1, max(0, (t - third_onset) / duration));
    ramp_up = u^2 * (3 - 2*u);
    ramp_down = v^2 * (3 - 2*v);
    ramp_third = w^2 * (3 - 2*w);
    weights = [0.2; 0.15 * ramp_up * (1 - ramp_down); 0.10 * ramp_third];
  otherwise
    error('Unknown hidden_case: %s', hc);
end
F = F0;
n = length(x);
dx = zeros(size(x));

for i = 1:n
  % set matlab-style index (1 starts)
  im2 = mod(i-3, n) + 1;
  im1 = mod(i-2, n) + 1;
  ip1 = mod(i,   n) + 1;
  switch hc
    case 'X'
      hidden_terms = 0;
    case {'A', 'B'}
      hidden_terms = weights(1) * x(i) * x(ip1);
    case 'C'
      hidden_terms = weights(1) * x(i) * x(ip1) ...
                   + weights(2) * x(im1) * x(i) ...
                   + weights(3) * x(im1) * x(ip1);
  end
  dx(i) = (x(ip1) - x(im2)) * x(im1) - x(i) + F + hidden_terms;
end
if nargin >= 5
  dx = dx + eval_sindy_correction_fast(x, coeffs, sindy_terms);
end
end
