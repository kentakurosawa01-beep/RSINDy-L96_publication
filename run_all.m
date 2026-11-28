function run_all()
%RUN_ALL  Rerun the 15 experiments and the analyses behind Figs. 3-9.
%   Run `run_all` from MATLAB (any working directory). PySINDy is called
%   through the interpreter named by the environment variable RSINDY_PYTHON
%   (default: python3); it must provide the packages in requirements.txt.
%
%   Outputs (all under results/):
%     experiments/  one MAT file per experiment (Cases A, B, C x 5 methods)
%     analysis/     processed MAT files (the analysis results)
%     figures/      simple PNG views of the Fig. 3-9 results, saved by the
%                   analysis scripts (not the journal figure design)
%     run_info.txt  MATLAB/Python/package versions and experiment settings
%     run_all.log   console log

pkg = fileparts(mfilename('fullpath'));
res_dir = fullfile(pkg, 'results');
exp_dir = fullfile(res_dir, 'experiments');
for d = {exp_dir, fullfile(res_dir, 'analysis'), fullfile(res_dir, 'figures')}
  if ~isfolder(d{1}), mkdir(d{1}); end
end

old_dir = pwd;
old_path = path;
restore = onCleanup(@() restore_session(old_dir, old_path));
addpath(fullfile(pkg, 'core'));
diary(fullfile(res_dir, 'run_all.log'));

% Paper name, then use_sindy, use_parameter_estimation (CE), use_outerloop,
% use_constant_pe. DA + PE estimates one constant c added to Lorenz-96.
methods = { ...
  'DA',                    false, false, false, false; ...
  'DA + PE',               true,  true,  false, true; ...
  'DA + RSINDy',           true,  false, false, false; ...
  'DA + RSINDy + CE',      true,  true,  false, false; ...
  'DA + RSINDy + CE + OL', true,  true,  true,  false};
cases = {'A', 'B', 'C'};

record_run_info(fullfile(res_dir, 'run_info.txt'), methods, cases);

for c = 1:numel(cases)
  for m = 1:size(methods, 1)
    [DA, MODEL, OBS, SINDY] = experiment_settings(methods(m, :), cases{c});
    fprintf('\n=== Experiment: %s, Case %s ===\n', methods{m, 1}, cases{c});
    rsindy_experiment(DA, MODEL, OBS, SINDY, ...
        fullfile(exp_dir, result_filename(DA, SINDY, MODEL)));
    close all;
  end
end

% Order matters: later scripts read MAT files written by earlier ones.
% The scripts that complete the data of a figure also save its simple view.
analyses = {'compute_forecast_rmse', 'compute_learned_terms', 'compute_forecasts', ...
            'compute_missing_dynamics', 'compute_dape', ...
            'compute_forecast_statistics_dape', 'compute_missing_dynamics_dape'};
for k = 1:numel(analyses)
  fprintf('\n=== Analysis: %s ===\n', analyses{k});
  run_script(fullfile(pkg, 'analysis', [analyses{k} '.m']));
  close all;
end

fprintf('\nDone. Results are in %s\n', res_dir);
end

function [DA, MODEL, OBS, SINDY] = experiment_settings(method, hidden_case)
% Defaults from read_nml, overridden by the paper settings: 5-year
% experiments, 40 members, 12-month pretraining, monthly Outer Loop with a
% one-month window, and common selection rate 0.2.
DA    = read_nml('DA');
MODEL = read_nml('L96');
OBS   = read_nml('OBS');
SINDY = read_nml('SINDy');

MODEL.hidden_case = hidden_case;
MODEL.exp_years   = 5;
DA.ens_size       = 40;

SINDY.use_sindy                = method{2};
SINDY.use_parameter_estimation = method{3};
SINDY.use_outerloop            = method{4};
SINDY.use_constant_pe          = method{5};
SINDY.outerloop_months         = 1;
SINDY.outerloop_window_months  = 1;
SINDY.pretrain_months          = 12;
SINDY.common_selection_rate    = 0.2;
end

function out = read_nml(input_mode)
% Default settings. The structs are saved with every result, so fields that
% the code does not use (asm_type, cor_leng, obs_type) are kept as well.
switch input_mode
  case 'DA'
    out.asm_type = 1; % ETKF
    out.ens_size = 40; % Number of ensemble members
    out.inf_rtpp = 0.00; % RTPP
    out.inf_rtps = 0.00; % RTPS
    out.inf_ETKF = 1.05; % Multiplicative inflation in the ETKF
    out.cor_leng = 9999.99; % Correlation length (no localization)
    out.dawindow = 1; % DA window size
  case 'L96'
    out.mdl_dt = 0.01;
    out.mdl_1h = 0.05/6; % Model time units per hour
    out.mdl_Nx = 40;
    out.mdl_FF = 8.0;
    out.exp_years = 5.0;  % Evaluation duration [365-day years]
    out.hidden_case = 'C'; % A: constant, B: periodic coefficient, C: emergence and disappearance
  case 'OBS'
    out.obs_freq = 0.01; % 1.2 hours (1 day = 0.2 model time units)
    out.obs_type = 1; % linear
    out.obs_stdv = 1.0; % observation error std (must be > 0 for ETKF)
    out.obs_nums = 20;
  case 'SINDy'
    out.use_sindy    = false; % Enable residual SINDy correction
    % SINDy identification, shared by pretraining and the Outer Loop
    out.local_radius = 1;      % Local library uses x_{i-r}..x_{i+r}
    out.poly_degree  = 2;      % Polynomial degree of the local library
    out.sindy_threshold = 0.03; % STLSQ threshold; also selects Outer Loop increments
    out.sindy_alpha = 0.01;     % STLSQ ridge regularization
    % Minimum grid fraction selecting a relative term; 0.2 means 8 of 40 grids.
    out.common_selection_rate = 0.2;
    % Past training duration [30-day months], before evaluation (t >= 0).
    out.pretrain_months = 60;

    % Coefficient estimation (CE in the paper) by the ETKF
    out.use_parameter_estimation = true;
    out.prune_threshold = 0.01; % Estimated if abs(coefficient) > threshold; also Outer Loop pruning
    % Coefficient RTPP: (1-alpha)*analysis + alpha*forecast perturbations.
    out.theta_rtpp       = 0.0;
    % After RTPP: theta = theta_f + rate * (theta_a_rtpp - theta_f).
    out.theta_learning_rate = 1;
    out.theta_spread     = 0.05;  % Relative spread for initial/new common coefficients
    out.theta_abs_spread = 0.02;  % Absolute spread floor at initialization, not during PE
    % DA + PE: skip SINDy identification and estimate only one constant c
    % shared by all variables (feature '1', initial mean 0). Needs use_sindy and PE.
    out.use_constant_pe  = false;

    % Outer Loop: periodic re-identification
    out.use_outerloop    = true;
    out.outerloop_months = 1;         % Outer Loop period [months]
    out.outerloop_window_months = 1;  % Training window [months]
    % Fraction of the identified increment added to an existing term (0-1)
    out.outerloop_learning_rate = 0.95;

    if out.use_sindy == false
      out.use_parameter_estimation = false;
      out.use_outerloop = false;
    end
  otherwise
    error('Invalid input mode');
end
end

function filename = result_filename(DA, SINDY, MODEL)
% Result file names read by the analysis scripts. Settings that a method
% does not use are written as 999.
if SINDY.use_constant_pe
  filename = sprintf('ens%d_dape_ey%02d_hc%s.mat', ...
      DA.ens_size, round(MODEL.exp_years), MODEL.hidden_case);
  return;
end
olm = SINDY.outerloop_months;
olw = SINDY.outerloop_window_months;
pm  = SINDY.pretrain_months;
if ~SINDY.use_sindy
  [olm, olw, pm] = deal(999);
  common_token = '_cs999';
else
  if ~SINDY.use_outerloop
    [olm, olw] = deal(999);
  end
  common_token = sprintf('_cs%03d', round(100 * SINDY.common_selection_rate));
end
filename = sprintf('ens%d_sindy%d_pe%d_ol%d_olm%03d_olw%03d_pm%03d%s_ey%02d_hc%s.mat', ...
    DA.ens_size, logical(SINDY.use_sindy), logical(SINDY.use_parameter_estimation), ...
    logical(SINDY.use_outerloop), olm, olw, pm, common_token, ...
    round(MODEL.exp_years), MODEL.hidden_case);
end

function run_script(script)
% Analysis scripts start with `clear all`; running them here keeps that from
% touching the caller's workspace.
run(script);
end

function record_run_info(file, methods, cases)
python = getenv('RSINDY_PYTHON');
if isempty(python)
  python = 'python3';
end
probe = ['import sys; from importlib.metadata import version as v; ' ...
         'print(\"executable: \" + sys.executable); ' ...
         'print(\"python: \" + sys.version.split()[0]); ' ...
         '[print(p + \": \" + v(p)) for p in (\"pysindy\", \"numpy\", \"scipy\", \"scikit-learn\")]'];
[status, py_info] = system(sprintf('"%s" -c "%s"', python, probe));
if status ~= 0
  error('run_all:python', 'Python check failed for RSINDY_PYTHON="%s":\n%s', python, py_info);
end

fid = fopen(file, 'w');
closer = onCleanup(@() fclose(fid));
fprintf(fid, 'date: %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
fprintf(fid, 'matlab: %s\n', version);
fprintf(fid, 'platform: %s\n', computer);
fprintf(fid, 'RSINDY_PYTHON: %s\n%s\n', python, strtrim(py_info));
fprintf(fid, ['experiments (other settings: read_nml in run_all.m; the full DA, MODEL, OBS, ' ...
              'SINDY structs are saved in each MAT file):\n']);
for c = 1:numel(cases)
  for m = 1:size(methods, 1)
    [DA, MODEL, ~, SINDY] = experiment_settings(methods(m, :), cases{c});
    fprintf(fid, ['  %-22s Case %s  %s  use_sindy=%d use_parameter_estimation=%d ' ...
                  'use_outerloop=%d use_constant_pe=%d exp_years=%g ens_size=%d ' ...
                  'pretrain_months=%g outerloop_months=%g outerloop_window_months=%g ' ...
                  'common_selection_rate=%g\n'], ...
            methods{m, 1}, cases{c}, result_filename(DA, SINDY, MODEL), ...
            SINDY.use_sindy, SINDY.use_parameter_estimation, SINDY.use_outerloop, ...
            SINDY.use_constant_pe, MODEL.exp_years, DA.ens_size, SINDY.pretrain_months, ...
            SINDY.outerloop_months, SINDY.outerloop_window_months, SINDY.common_selection_rate);
  end
end
end

function restore_session(old_dir, old_path)
diary off;
cd(old_dir);
path(old_path);
end
