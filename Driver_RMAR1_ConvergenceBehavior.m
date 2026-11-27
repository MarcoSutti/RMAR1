% Script: Driver_RMAR1_ConvergenceBehavior.m
% Purpose: Runs RMAR1 and optionally plots objective and gradient convergence, including
%          the accepted fine-level smoothing steps within each cycle, then
%          plots the extreme singular values of the outer iterates.

% Created:     2026.08 by Marco Sutti.
% Last change: 2026.11.23
%
% Press Run to compute LYAP, NPDE and SACE and export the convergence
% and dual-axis singular-value PDFs.
% Edit problem_types below to select the problems for an interactive run.
% The workspace variable convergence_results contains the histories, traces,
% and PDF paths for all selected problems. The individual config, history,
% trace, and output file variables correspond to the last problem run.
% Shared numerical routines are used directly; no other driver is called.
%

%   Nov 22, 2026:
%       Run LYAP, NPDE, and stationary Allen-Cahn in one invocation.
%       Use theta_H = 0.02 and 2/10 smoothing for LYAP and NPDE.
%       Use theta_H = 1e-3, 2/5 smoothing, and a 200-iteration coarse
%       ARC initialization cap for stationary Allen-Cahn.
%       Use ranks 5, 5 and 2, levels 10 to 4, and a finest-level
%       gradient tolerance of 1e-7 for all three problems.
%       Use zero forcing by default for SACE and allow the unscaled NPDE load.
%       Save the forced histories, reference and plots under separate names.

%   Nov 12, 2026:
%       Start each new recursive solve at the common lambda_0.
%       Continue adaptive updates only within the same fixed-model solve.
%       Preserve inherited model corrections and regularization terms.
%       Require coarsest RAR1 lambda_0 overrides to match lambda_0.
%       Exclude traces using persistent per-level seeds from reuse.

%   Nov 6, 2026:
%       Record and plot the extreme singular values of all outer iterates.
%       Export the extreme singular values on dual linear axes.
%       Add an option to disable figure creation and PDF export.

%   Oct 27, 2026:
%       Label relative objective error as err-$f$.

%   Oct 26, 2026:
%       Staged smoothing traces before replacing existing result files.
%       Use the shared problem-name formatter for plot text.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Preserve settings supplied by automated manuscript callers.
if ~exist( 'convergence_behavior_overrides', 'var' )
    close all; clear; clc;
end

%% Editable parameters
root = fileparts( mfilename( 'fullpath' ) );   % Project root inferred from this script location.
config = struct( );                            % Fresh configuration structure for this run.

% Problem and hierarchy. 'NPDE' selects the cubic model.
problem_types = {'LYAP', 'NPDE', 'SACE'};   % Models to run; use one entry for a single problem.
config.pars_problem.problem_type = problem_types{1};   % Default model for automated callers without an override.
config.pars_problem.lambda = 10;               % Nonlinear model coefficient, used only for NPDE models.
config.pars_problem.epsilon = 0.02;            % Diffusion coefficient for stationary Allen-Cahn.
config.pars_problem.sace_forcing = 'zero';     % Select 'zero' or 'NPDE' (unscaled) for SACE.
config.pars_problem.retr_type = 'ortho_ao';    % Manifold retraction: ortho_ao or metric.
config.pars_problem.K = 5;                     % Prescribed rank on every grid; must satisfy K <= 2^lev_coarsest - 1.
config.pars_ML.lev_finest = 10;                % Finest grid level; its side length is 2^level + 1.
config.pars_ML.lev_coarsest = 4;               % Coarsest grid level; must satisfy K <= 2^lev_coarsest - 1 (Dirichlet interior size).
config.pars_ML.sigma = 1/2;                    % Transfer scaling: prolongation P = transpose(R_FW) / sigma.
config.seed = 1;                               % Random seed for hierarchy setup and the RMAR1 solve.

% Accepted pre/post smoothing steps and their stopping options.
config.pre.maxiter = 2;          % Maximum accepted presmoothing steps per cycle.
config.pre.minstepsize = 1e-10;   % Stop smoothing when the step norm falls below this threshold.
config.pre.tolgradnorm = 1e-12;   % Presmoothing gradient-norm stopping tolerance.
config.pre.verbosity = 0;         % Presmoother console output level; 0 is silent.
config.post = config.pre;         % Initialize postsmoothing options from the presmoothing options.
config.post.maxiter = 10;          % Maximum accepted postsmoothing steps per cycle.

% Coarsest ARC budget in 'fixed' mode (maximum ARC iterations).
% In 'accuracy' mode, max_arc_iterations below replaces this budget.
config.coarse.maxiter = 1;           % ARC iteration cap on the coarsest grid in fixed mode.
config.coarse.tolgradnorm = 1e-12;   % Coarsest ARC gradient tolerance; disabled in accuracy mode.
config.coarse.verbosity = 0;         % Coarsest ARC console output level; 0 is silent.

% Outer RMAR1 iteration and regularization parameters.
% Each new recursive solve starts at lambda_0; cycles on the same fixed
% model continue its local updates. Inherited model terms remain fixed.
config.pars_RMAR1.maxiter = 100;                 % Maximum number of outer RMAR1 cycles.
config.pars_RMAR1.tolgradnorm = 1e-7;            % Absolute fine-grid gradient norm required for convergence.
config.pars_RMAR1.verbosity = 0;                 % RMAR1 output level; 0 is silent, 2 includes cycle details.
config.pars_RMAR1.kappa_H = 0.1;                 % Minimum coarse/fine gradient-norm ratio permitting recursion.
config.pars_RMAR1.tol_coarse_gradient = 0;   % Absolute restricted-gradient threshold permitting recursion.
config.pars_RMAR1.gamma = 1;                     % Recursive child cycles per coarse correction in fixed mode.
config.pars_RMAR1.lambda_0 = 1e-4;                % Common initial adaptive parameter for each recursive solve.
config.pars_RMAR1.eta_1 = 0.25;                  % Actual/predicted reduction ratio required to accept a step.
config.pars_RMAR1.eta_2 = 0.70;                   % Very-successful-step threshold for reducing regularization.
config.pars_RMAR1.gamma_1 = 0.85;                 % Successful-step reduction factor; gamma_2 < gamma_1 < 1.
config.pars_RMAR1.gamma_2 = 0.3;                 % Very-successful-step reduction factor; 0 < gamma_2 < gamma_1.
config.pars_RMAR1.gamma_3 = 3;                   % Multiplicative factor for increasing regularization (> 1).
config.pars_RMAR1.lambda_min = 1e-6;             % Lower bound on adaptive regularization parameters.
config.pars_RMAR1.reject_max = 50;               % Maximum consecutive rejected outer steps before stopping.
config.pars_RMAR1.max_reject_recursive = 20;     % Maximum parent rescaling attempts for a recursive correction.

% Coarse stopping policy:
% 'fixed': ARC uses config.coarse.maxiter; RAR1 uses
%          fixed_coarsest_iterations (attempts, including rejected trials).
% 'accuracy': stop when the coarse accuracy criterion is satisfied.
%          max_arc_iterations or max_rar1_iterations caps the chosen solver;
%          Inf removes that cap. An unmet criterion at the cap raises an error.
% max_inner_cycles caps recursive RMAR1 cycles on intermediate levels.
config.pars_RMAR1.coarse_stop.mode = 'accuracy';           % Certified coarse stopping; fixed budgets are optional experiments.
config.pars_RMAR1.coarse_stop.theta_H = 0.02;              % Coarse gradient/total-step accuracy factor; smaller is stricter.
config.pars_RMAR1.coarse_stop.max_inner_cycles = Inf;      % Intermediate-level cycle cap in accuracy mode; Inf is unlimited.
config.pars_RMAR1.coarse_stop.max_arc_iterations = Inf;    % Coarsest ARC iteration cap in accuracy mode; Inf is unlimited.
config.pars_RMAR1.coarse_stop.max_rar1_iterations = Inf;   % Coarsest RAR1 attempt cap in accuracy mode; Inf is unlimited.
config.pars_RMAR1.coarse_stop.inner_maxtime = Inf;         % Time cap in seconds for the accuracy solve tree; Inf is unlimited.
config.pars_RMAR1.coarse_stop.min_core_rcond = 0;          % Minimum core reciprocal condition estimate; 0 disables this safeguard.
config.pars_RMAR1.coarse_stop.chart_relative_radius = Inf; % Local chart radius in (0,1); Inf disables this two-level RAR1 safeguard.

% Choose 'ARC' or 'RAR1' for the solver on the coarsest level only.
% Fixed-budget RAR1 requires use_stable_models = true (set below).
config.pars_RMAR1.coarse_stop.coarsest_solver = 'RAR1';          % Solver for the coarsest model: ARC or RAR1.
config.pars_RMAR1.coarse_stop.fixed_coarsest_iterations = 1;     % Fixed-mode RAR1 attempt budget, including rejected trials.
config.pars_RMAR1.coarse_stop.rar1_options = struct( );          % Coarsest RAR1 overrides; lambda_0 must match the common lambda_0.
config.pars_RMAR1.coarse_stop.chart_failure_policy = 'reject';   % Chart failure action: reject, or opt-in two-level Taylor fallback.
config.pars_RMAR1.coarse_stop.use_stable_models = true;          % Use factored model differences to reduce cancellation.

% Physical coarse-grid initialization, followed by prolongation only.
config.allen_cahn_start = 'random';                 % Coarse ARC start for Allen-Cahn: random or sine.
config.initialization_seed = 1;                     % Random seed for the physical coarse-grid initial solve.
config.initialization_options.maxiter = 100;        % Maximum ARC iterations for coarse-grid initialization.
config.initialization_options.tolgradnorm = 1e-8;   % Gradient tolerance required of the physical coarse initialization.
config.initialization_options.verbosity = 0;        % Initialization ARC console output level; 0 is silent.
config.initialization_options.allow_unconverged = false; % Require initialization convergence unless explicitly overridden.

% Settings specific to the interactive stationary Allen-Cahn experiment.
sace_defaults = struct( );
sace_defaults.pars_problem.K = 2;                     % Prescribed rank for the manuscript SACE experiment.
sace_defaults.pars_RMAR1.coarse_stop.theta_H = 1e-3;   % Coarse stopping factor.
sace_defaults.post.maxiter = 5;                       % Maximum accepted postsmoothing steps.
sace_defaults.initialization_options.maxiter = 200;   % Level-4 ARC initialization cap.

problem_defaults = struct( 'SACE', sace_defaults );

% Fixed-rank reference used to measure relative objective error.
% Existing references are reused unless recompute_reference is true.
% A newly computed reference must reach a gradient norm less than or equal to 1e-12.
config.reference_seed = 1;% Random seed for computing a missing or refreshed reference.
config.reference_options.maxiter = 500;          % Maximum iterations for a newly computed rank-K reference.
config.reference_options.tolgradnorm = 1e-14;    % Requested reference gradient tolerance; acceptance requires <= 1e-12.
config.reference_options.verbosity = 0;          % Reference solver output level; 0 is silent.
config.recompute_reference = false;              % Recompute the reference even if a matching MAT file exists.

config.execution = 'compute';    % Choose among:
                                 % 'compute': fresh solve with these parameters (the default).
                                 % 'reuse': reuse a trace only when all numerical settings match, else solve.
                                 % 'plot': redraw the saved trace only, using its recorded numerical settings.
config.num_threads = 1;          % Computational thread limit during this experiment.
config.make_plots = true;        % Create figures and enable PDF export. False disables both.
config.figure_visible = 'on';    % Figure visibility when make_plots is true; off still exports PDFs.
config.figure_outer_position = [ 0 0.05 0.50 0.95 ];     % Normalized [left bottom width height] of the complete figure window.
config.legend_location = 'northeast';   % Legend corner: southwest, southeast, northwest, or northeast.
config.legend_inset = 8;               % Inset from adjacent axes edges in MATLAB points; 8 keeps automatic padding.
config.legend_font_size = 14;          % Font size of all legend text, including the title, in points.
config.legend_show_coarse_stopping = false;    % Show the solver and rule even for accuracy-based RAR1 runs.
config.result_directory = fullfile( root, 'results' );   % Destination for experiment history and smoothing-trace MAT files.
config.plot_directory = fullfile( root, 'plots' );       % Destination for exported vector PDF plots.
config.reference_directory = fullfile( root, 'reference_solutions' );   % Directory containing reusable fixed-rank reference MAT files.

%% Run the selected experiments and optionally export their PDFs
% Batch reproduction selects one problem for the convergence and singular-value plots.
if exist( 'convergence_behavior_overrides', 'var' )
    if isfield( convergence_behavior_overrides, 'pars_problem' ) && ...
            isfield( convergence_behavior_overrides.pars_problem, 'problem_type' ) && ...
            strcmp( normalizeProblemType( convergence_behavior_overrides.pars_problem.problem_type ), 'SACE' )
        config = mergeConfiguration( config, sace_defaults );
    end
    config = mergeConfiguration( config, convergence_behavior_overrides );
    problem_types = { config.pars_problem.problem_type };
    problem_defaults = struct( );
    clear convergence_behavior_overrides
end
base_config = config;
convergence_results = struct( );
for j = 1:numel( problem_types )
    config = base_config;
    config.pars_problem.problem_type = problem_types{j};
    [ history, trace, output_file, singular_values_dual_axis_output_file, config ] = runConvergenceExperiment( config, root, problem_defaults );
    convergence_results( j ).problem_type = config.pars_problem.problem_type;
    convergence_results( j ).history = history;
    convergence_results( j ).trace = trace;
    convergence_results( j ).output_file = output_file;
    convergence_results( j ).singular_values_dual_axis_output_file = singular_values_dual_axis_output_file;
end


%% ========================================================================
% OTHER FUNCTIONS
%==========================================================================
% Local numerical and plotting helpers
function [ history, trace, output_file, singular_values_dual_axis_output_file, selected_config ] = runConvergenceExperiment( config, root, problem_defaults )

% function [ history, trace, output_file, singular_values_dual_axis_output_file, selected_config ] = runConvergenceExperiment( config, root, problem_defaults )
% Purpose: Runs or reloads the selected experiment, saves its histories, and
%          exports the convergence and singular-value plots, then restores the session.
% Created:     2026.10.30
% Last change: 2026.11.12

validateattributes( config.num_threads, {'numeric'}, {'scalar', 'integer', 'positive'} );
old_path = path;
old_rng = rng;
old_dir = pwd;
old_threads = maxNumCompThreads( config.num_threads );
cleanup = onCleanup( @( ) restoreSession( old_path, old_rng, old_dir, old_threads ) );
cd( root );
setupRMLARPath( root );
problem_type = normalizeProblemType( config.pars_problem.problem_type );
if isfield( problem_defaults, problem_type )
    config = mergeConfiguration( config, problem_defaults.( problem_type ) );
end
config.pars_problem.problem_type = problem_type;
selected_config = config;
fprintf( '\n%s convergence experiment\n', problem_type );
if strcmp( problem_type, 'SACE' )
    config.allen_cahn_start = validatestring( config.allen_cahn_start, {'random', 'sine'} );
    config.pars_problem.sace_forcing = saceForcing( config.pars_problem );
    selected_config.pars_problem.sace_forcing = config.pars_problem.sace_forcing;
else
    config.pars_problem = rmfield( config.pars_problem, {'epsilon', 'sace_forcing'} );
    config = rmfield( config, 'allen_cahn_start' );
end
config.pars_RMAR1 = rmar1CoarseStopDefaults( config.pars_RMAR1 );
config.execution = validatestring( config.execution, {'compute', 'reuse', 'plot'} );
config.figure_visible = validatestring( config.figure_visible, {'on', 'off'} );
config.legend_location = validatestring( config.legend_location, {'southwest', 'southeast', 'northwest', 'northeast'} );
validateConfiguration( config );
stem = sprintf( 'RMAR1_%s_lev%d_to_%d_K%d_pre%d_post%d_arcCoarseStart', ...
    getProblemOutputName( problem_type ), config.pars_ML.lev_finest, config.pars_ML.lev_coarsest, ...
    config.pars_problem.K, config.pre.maxiter, config.post.maxiter );
if strcmp( problem_type, 'SACE' )
    stem = [ stem saceParameterTag( config.pars_problem ) ];
elseif ~strcmp( problem_type, 'LYAP' ) && config.pars_problem.lambda~=10
    stem = sprintf( '%s_lambda%g', stem, config.pars_problem.lambda );
end
untagged_stem = stem;
solver = validatestring( upper( char( config.pars_RMAR1.coarse_stop.coarsest_solver ) ), {'ARC', 'RAR1'} );
config.pars_RMAR1.coarse_stop.coarsest_solver = solver;
% Separate all solver/stopping-mode combinations in every experiment output.
solver_mode_stem = sprintf( '%s_%s_%s', stem, solver, config.pars_RMAR1.coarse_stop.mode );
tolerance_stem = stoppingToleranceStem( solver_mode_stem, config.pars_RMAR1.coarse_stop );
stem = sprintf( '%s_kappa_H_%s', tolerance_stem, numericFilenameValue( config.pars_RMAR1.kappa_H ) );
source_file = fullfile( config.result_directory, [ stem '.mat' ] );
trace_file = fullfile( config.result_directory, [ stem '_smoothingTrace.mat' ] );
saved_trace_file = trace_file;
saved_source_file = source_file;
if ~strcmp( config.execution, 'compute' ) && ~isfile( trace_file )
    candidates = {stem};
    if strcmp( problem_type, 'SACE' )
        candidates = [ candidates strrep( stem, 'RMAR1_SACE_', 'RMAR1_Allen_Cahn_' ) ];
    end
    if strcmp( config.execution, 'plot' )
        % Plot-only compatibility with filenames used before tolerance and solver tags.
        older_stems = {tolerance_stem, ...
            strrep( stem, '_accuracy', '_riemannian' ), ...
            strrep( tolerance_stem, '_accuracy', '_riemannian' ), ...
            strrep( solver_mode_stem, '_accuracy', '_riemannian' ), ...
            solver_mode_stem, untagged_stem, ...
            strrep( untagged_stem, 'RMAR1_', 'RMAR1_MeshStudy_' )};
        candidates = [ candidates older_stems ];
        if strcmp( problem_type, 'SACE' )
            candidates = [ candidates strrep( older_stems, '_SACE_', '_Allen_Cahn_' ) ];
        end
    end
    candidates = [ candidates strrep( candidates, '_arcCoarseStart', '_arcConvergenceStart' ), ...
        strrep( candidates, '_arcCoarseStart', '_coarseStart' ) ];
    for candidate = candidates
        legacy_trace = fullfile( config.result_directory, [ candidate{1} '_smoothingTrace.mat' ] );
        if isfile( legacy_trace )
            saved_trace_file = legacy_trace;
            saved_source_file = fullfile( config.result_directory, [ candidate{1} '.mat' ] );
            break
        end
    end
end
% Output locations, plotting options and execution mode do not change a run.
numerical_config = rmfield( config, {'execution', 'make_plots', 'figure_visible', 'figure_outer_position', 'legend_location', 'legend_inset', 'legend_font_size', 'legend_show_coarse_stopping', ...
    'result_directory', 'plot_directory', 'reference_directory'} );
% Distinguish this algorithm from traces using persistent per-level seeds.
numerical_config.recursive_regularization = 'common_lambda_0';
numerical_config.algorithm = 'riemannian_mar1_revised';
numerical_config.tangent_transfer = 'ambient_projected_adjoint';
numerical_config.smoothing_regularization = 'separate_state';
reuse_trace = false;
if isfile( saved_trace_file ) && ~strcmp( config.execution, 'compute' )
    saved = load( saved_trace_file, 'trace' );
    assert( isfield( saved, 'trace' ), 'ConvergenceBehavior:SavedTrace', ...
        'Missing trace in %s.', saved_trace_file );
    trace = saved.trace;
    trace.pars_problem.problem_type = normalizeProblemType( trace.pars_problem.problem_type );
    if strcmp( trace.pars_problem.problem_type, 'SACE' )
        trace.pars_problem.sace_forcing = saceForcing( trace.pars_problem );
    end
    if isfield( trace, 'configuration' ) && isfield( trace.configuration, 'pars_problem' ) && ...
            isfield( trace.configuration.pars_problem, 'problem_type' )
        trace.configuration.pars_problem.problem_type = normalizeProblemType( trace.configuration.pars_problem.problem_type );
        if strcmp( trace.configuration.pars_problem.problem_type, 'SACE' )
            trace.configuration.pars_problem.sace_forcing = saceForcing( trace.configuration.pars_problem );
        end
    end
    if strcmp( config.execution, 'plot' )
        recorded = rmar1CoarseStopDefaults( trace.pars_RMAR1 );
        recorded_solver = validatestring( upper( char( recorded.coarse_stop.coarsest_solver ) ), {'ARC', 'RAR1'} );
        stem = sprintf( '%s_%s_%s', untagged_stem, recorded_solver, recorded.coarse_stop.mode );
        stem = stoppingToleranceStem( stem, recorded.coarse_stop );
        stem = sprintf( '%s_kappa_H_%s', stem, numericFilenameValue( recorded.kappa_H ) );
    end
    assert( strcmp( trace.pars_problem.problem_type, problem_type ) && ...
        trace.pars_problem.K==config.pars_problem.K && ...
        trace.pars_problem.lambda==config.pars_problem.lambda && ...
        ( ~strcmp( problem_type, 'SACE' ) || ( isfield( trace.pars_problem, 'epsilon' ) && ...
          trace.pars_problem.epsilon==config.pars_problem.epsilon && ...
          strcmp( trace.pars_problem.sace_forcing, config.pars_problem.sace_forcing ) ) ) && ...
        trace.pars_ML.lev_finest==config.pars_ML.lev_finest && ...
        trace.pars_ML.lev_coarsest==config.pars_ML.lev_coarsest && ...
        trace.pre.maxiter==config.pre.maxiter && trace.post.maxiter==config.post.maxiter, ...
        'ConvergenceBehavior:SavedTrace', 'Saved trace does not match its selected parameters.' );
    reuse_trace = strcmp( config.execution, 'plot' ) || ...
        ( isfield( trace, 'configuration' ) && ...
        isequaln( trace.configuration, numerical_config ) && ~config.recompute_reference && ...
        all( isfield( trace.outer, {'sigma_max', 'sigma_min'} ) ) );
end
if strcmp( config.execution, 'plot' )
    assert( reuse_trace, 'ConvergenceBehavior:MissingTrace', ...
        'Plot mode requires a saved trace: %s.', trace_file );
end
if reuse_trace
    trace_file = saved_trace_file;
    source_file = saved_source_file;
    trace.source_file = source_file;
    history = [ ];
    if isfile( source_file )
        saved = load( source_file, 'history' );
        history = saved.history;
    end
    fprintf( 'Reusing smoothing trace: %s\n', trace_file );
else
    [ history, trace ] = computeConvergenceTrace( config, source_file, numerical_config );
    if ~isfolder( config.result_directory )
        mkdir( config.result_directory );
    end
    saveRMLARMat( source_file, struct( 'history', history ) );
    saveRMLARMat( trace_file, struct( 'trace', trace ) );
    fprintf( 'Saved history: %s\nSaved smoothing trace: %s\n', source_file, trace_file );
end
output_file = '';
singular_values_dual_axis_output_file = '';
if config.make_plots
    [ output_file, singular_values_dual_axis_output_file ] = plotTrace( trace, trace_file, config.plot_directory, stem, ...
        problem_type, config.figure_visible, config.figure_outer_position, config.legend_location, config.legend_inset, config.legend_font_size, config.legend_show_coarse_stopping );
end
end

function [ forcing ] = saceForcing( p )

% Older unforced histories and references have no forcing selector.
forcing = 'zero';
if isfield( p, 'sace_forcing' )
    forcing = validatestring( p.sace_forcing, {'zero', 'NPDE'} );
end
end

function [ tag ] = saceParameterTag( p )

tag = [ '_epsilon_' numericFilenameValue( p.epsilon ) ];
forcing = saceForcing( p );
if ~strcmp( forcing, 'zero' )
    tag = [ tag '_forcing_' forcing ];
end
end

function [ text ] = numericFilenameValue( value )

% function [ text ] = numericFilenameValue( value )
% Purpose: Formats a numeric value with the fewest significant digits that
%          recover it exactly, keeping parameter filenames distinct.
% Created:     2026.10.30
% Last change: 2026.10.30

% Use the shortest significant-digit representation that recovers the value.
for precision = 1:17
    text = sprintf( '%.*g', precision, value );
    if str2double( text )==value
        return
    end
end
end

function [ stem ] = stoppingToleranceStem( stem, coarse_stop )

% function [ stem ] = stoppingToleranceStem( stem, coarse_stop )
% Purpose: Appends the coarse accuracy tolerance to the output filename stem when
%          accuracy stopping is selected.
% Created:     2026.10.30
% Last change: 2026.10.30

% Round-trip precision keeps distinct double-valued tolerances distinct.
% The tolerance suffix appears in the PDFs, history MAT, and smoothing-trace MAT.
if strcmp( coarse_stop.mode, 'accuracy' )
    stem = sprintf( '%s_theta_H_%.17g', stem, coarse_stop.theta_H );
end
end

function validateConfiguration( c )

% function validateConfiguration( c )
% Purpose: Checks the hierarchy, rank, seeds, iteration budgets, and tolerances
%          before running the convergence experiment.
% Created:     2026.10.30
% Last change: 2026.10.30

validateattributes( c.pars_ML.lev_coarsest, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 15} );
validateattributes( c.pars_ML.lev_finest, {'numeric'}, ...
    {'scalar', 'integer', '>', c.pars_ML.lev_coarsest, '<=', 16} );
validateattributes( c.pars_ML.sigma, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( c.pars_problem.K, {'numeric'}, ...
    {'scalar', 'integer', 'positive'}, mfilename, 'config.pars_problem.K' );
max_rank = 2^c.pars_ML.lev_coarsest-1;
assert( c.pars_problem.K<=max_rank, 'ConvergenceBehavior:RankTooLarge', ...
    [ 'Selected rank K=%d is too large for coarsest level ell_c=%d. ' ...
      'The maximum allowed rank on this level is %d (2^ell_c - 1), ' ...
      'because the Dirichlet boundary rows and columns are fixed to zero. ' ...
      'Reduce K or increase config.pars_ML.lev_coarsest.' ], ...
    c.pars_problem.K, c.pars_ML.lev_coarsest, max_rank );
validateattributes( c.pars_problem.lambda, {'numeric'}, {'scalar', 'real', 'finite'} );
if strcmp( c.pars_problem.problem_type, 'SACE' )
    validateattributes( c.pars_problem.epsilon, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
end
for value = [ c.seed, c.initialization_seed, c.reference_seed ]
    validateattributes( value, {'numeric'}, {'scalar', 'integer', '>=', 0, '<=', 2^32-1} );
end
for options = {c.pre, c.post, c.coarse, c.initialization_options, c.reference_options, c.pars_RMAR1}
    validateattributes( options{1}.maxiter, {'numeric'}, {'scalar', 'integer', '>=', 0} );
    validateattributes( options{1}.tolgradnorm, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'positive'} );
end
validateattributes( c.pars_RMAR1.kappa_H, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative'} );
validateattributes( c.make_plots, {'logical'}, {'scalar'} );
validateattributes( c.legend_show_coarse_stopping, {'logical'}, {'scalar'} );
validateattributes( c.figure_outer_position, {'numeric'}, ...
    {'vector', 'numel', 4, 'real', 'finite'} );
assert( all( c.figure_outer_position( 3:4 )>0 ), ...
    'ConvergenceBehavior:FigurePosition', 'Figure width and height must be positive.' );
validatestring( c.legend_location, {'southwest', 'southeast', 'northwest', 'northeast'} );
validateattributes( c.legend_inset, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'} );
validateattributes( c.legend_font_size, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( c.recompute_reference, {'logical'}, {'scalar'} );
end

function [ history, trace ] = computeConvergenceTrace( c, source_file, numerical_config )

% function [ history, trace ] = computeConvergenceTrace( c, source_file, numerical_config )
% Purpose: Runs RMAR1 once with smoothing diagnostics and builds the saved outer
%          history and reference-based convergence trace.
% Created:     2026.10.30
% Last change: 2026.11.06

rng( c.seed );
setup = prepareRMAR1RMGLSCase( c.pars_problem, c.pars_ML, c.pars_RMAR1, [ ] );
use_sine_start = strcmp( c.pars_problem.problem_type, 'SACE' ) && strcmp( c.allen_cahn_start, 'sine' );
[ X0, initialization ] = coarseStart( setup.hierarchy, c.pars_problem.K, ...
    c.initialization_options, c.initialization_seed, use_sine_start );
run_options.compute_reference_history = false;
run_options.collect_work_diagnostics = false;
run_options.record_smoothing_trace = true;
run_options.record_singular_values = true;
rng( c.seed );
[ X_final, stat, outer, ~, output ] = runRMAR1CoarseStartBenchmark( ...
    X0, setup.hierarchy, c.pre, c.post, c.coarse, c.pars_RMAR1, run_options );
assert( numel( outer.gradnorm )==output.iter+1 && ...
    numel( outer.cost )==output.iter+1 && ...
    numel( outer.sigma_max )==output.iter+1 && ...
    numel( outer.sigma_min )==output.iter+1 && ...
    isequal( outer.iteration, 0:output.iter ) && ...
    all( isfinite( outer.gradnorm ) ) && all( outer.gradnorm>=0 ) && ...
    all( isfinite( outer.cost ) ) && ...
    numel( stat.smoothing_trace.pre )==output.iter && ...
    numel( stat.smoothing_trace.post )==output.iter && ...
    output.converged==( outer.gradnorm( end )<=c.pars_RMAR1.tolgradnorm ), ...
    'ConvergenceBehavior:History', 'Invalid solver or smoothing history.' );
ref = getRankKReference( c, setup, X_final );
assert( abs( setup.pb_F.cost( ref.X_ref_rankK )-ref.F_ref_rankK ) <= ...
    1e-10*max( 1, abs( ref.F_ref_rankK ) ), ...
    'ConvergenceBehavior:Reference', 'Reference objective disagrees with this problem.' );

history.schema_version = 1;
history.method = 'RMAR1';
history.pars_problem = c.pars_problem;
history.pars_ML = c.pars_ML;
history.pars_RMAR1 = c.pars_RMAR1;
history.pre = c.pre;
history.post = c.post;
history.coarse = c.coarse;
history.seed = c.seed;
history.initialization = initialization;
history.outer = outer;
history.output = output;
history.solver_source = which( 'runRMAR1CoarseStartBenchmark' );
history.smoother_source = which( 'rmar1Smooth' );
for source_name = {'rmar1CoarseStopDefaults', 'rmar1AppendCoherentTerm', 'rmar1SmoothingOptions', 'rmar1TransferTangent'}
    source = which( source_name{1} );
    history.recursive_model_sources.( source_name{1} ) = ...
        struct( 'path', source, 'text', fileread( source ) );
end
history.created = datestr( now, 'yyyy.mm.dd HH:MM:SS' );
history.configuration = numerical_config;
trace.schema_version = 1;
trace.source_file = source_file;
trace.pars_problem = c.pars_problem;
trace.pars_ML = c.pars_ML;
trace.pars_RMAR1 = c.pars_RMAR1;
trace.pre = c.pre;
trace.post = c.post;
trace.outer = outer;
trace.smoothing = stat.smoothing_trace;
trace.reference_file = ref.file_path;
trace.F_ref_rankK = ref.F_ref_rankK;
trace.output = output;
trace.created = history.created;
trace.configuration = numerical_config;
fprintf( '%s: %d cycles, %d pre and %d post accepted steps; gradient %.4e.\n', ...
    c.pars_problem.problem_type, output.iter, ...
    sum( cellfun( @numel, trace.smoothing.pre ) ), ...
    sum( cellfun( @numel, trace.smoothing.post ) ), outer.gradnorm( end ) );
if ~output.converged
    warning( 'ConvergenceBehavior:NotConverged', ...
        'RMAR1 stopped before reaching the requested gradient tolerance (%s).', output.stop_reason );
end
end

function [ X0, initialization ] = coarseStart( hierarchy, K, options, seed, use_sine_start )
[ X0, initialization ] = rmar1CoarseInitialization( hierarchy, K, options, seed, use_sine_start );
end

function [ ref ] = getRankKReference( c, setup, X_final )

% function [ ref ] = getRankKReference( c, setup, X_final )
% Purpose: Loads or computes the fixed-rank reference solution and validates its
%          model, discretization, rank, and objective data.
% Created:     Not recorded
% Last change: 2026.10.30

p = c.pars_problem;
level = c.pars_ML.lev_finest;
ref_name = sprintf( '%s_Xref_rankK_lev_%d_K%d', getProblemOutputName( p.problem_type ), level, p.K );
if strcmp( p.problem_type, 'SACE' )
    ref_name = [ ref_name saceParameterTag( p ) ];
elseif ~strcmp( p.problem_type, 'LYAP' )
    ref_name = sprintf( '%s_lambda_%g', ref_name, p.lambda );
end
ref_file = fullfile( c.reference_directory, [ ref_name '.mat' ] );
if ~isfile( ref_file ) && ~c.recompute_reference && strcmp( p.problem_type, 'SACE' )
    legacy_file = strrep( ref_file, [ filesep 'SACE_' ], [ filesep 'Allen_Cahn_' ] );
    if isfile( legacy_file )
        ref_file = legacy_file;
    end
end
if ~isfile( ref_file ) || c.recompute_reference
    fprintf( 'Computing rank-%d reference: %s\n', p.K, ref_file );
    timer = tic;
    if strcmp( p.problem_type, 'SACE' )
        [ ref.X_ref_rankK, ref.info_tr, options_tr ] = refineAllenCahnReference( ...
            setup, X_final, p.epsilon, c.reference_options );
        Xref = ref.X_ref_rankK;
        ref.F_ref_rankK = setup.pb_F.cost( Xref );
        ref.X_ref_rankK_mat = Xref.U*Xref.S*Xref.V';
        ref.norm_X_ref_rankK = norm( ref.X_ref_rankK_mat, 'fro' );
    else
        reference_ML = c.pars_ML;
        reference_ML.lev_coarsest = level;
        rng( c.reference_seed );
        reference_setup = prepareRMAR1RMGLSCase( p, reference_ML, c.pars_RMAR1, [ ] );
        [ ref.X_ref_rankK, ref.F_ref_rankK, ref.X_ref_rankK_mat, ...
            ref.norm_X_ref_rankK, ref.info_arc ] = computeReferenceSolution( ...
                reference_setup.pb_F, reference_setup.X0, c.reference_options );
    end
    g = setup.pb_F.rgrad( ref.X_ref_rankK );
    ref.gradnorm_ref_rankK = setup.pb_F.M.norm( ref.X_ref_rankK, g );
    info.problem_type = p.problem_type;
    info.lev = level;
    info.n = setup.n_F;
    info.K = p.K;
    info.retr_type = p.retr_type;
    info.space = 'fixed-rank manifold';
    info.rank_constrained = true;
    if strcmp( p.problem_type, 'SACE' )
        info.solver = 'Manopt preconditioned trust-regions';
        info.options_tr = options_tr;
    else
        info.solver = 'Manopt ARC';
        info.options_arc = c.reference_options;
        info.rng_seed = c.reference_seed;
    end
    info.wall_time = toc( timer );
    if strcmp( p.problem_type, 'SACE' )
        info.epsilon = p.epsilon;
        info.sace_forcing = p.sace_forcing;
        info.initialization = 'Final RMAR1 iterate';
    elseif ~strcmp( p.problem_type, 'LYAP' )
        info.lambda = p.lambda;
    end
    ref.reference_info = info;
    if ~isfolder( c.reference_directory )
        mkdir( c.reference_directory );
    end
    saveRMLARMat( ref_file, ref );
else
    ref = load( ref_file );
end
assert( all( isfield( ref, {'X_ref_rankK', 'F_ref_rankK', 'reference_info'} ) ), ...
    'ConvergenceBehavior:Reference', 'Incomplete reference: %s.', ref_file );
info = ref.reference_info;
if strcmp( p.problem_type, 'SACE' )
    parameter_matches = isfield( info, 'epsilon' ) && info.epsilon==p.epsilon && ...
        strcmp( saceForcing( info ), p.sace_forcing );
else
    parameter_matches = strcmp( p.problem_type, 'LYAP' ) || ( isfield( info, 'lambda' ) && info.lambda==p.lambda );
end
assert( all( isfield( info, {'problem_type', 'lev', 'n', 'K'} ) ) && ...
    strcmp( normalizeProblemType( info.problem_type ), p.problem_type ) && ...
    info.lev==level && info.n==setup.n_F && info.K==p.K && ...
    parameter_matches && ...
    isequal( size( ref.X_ref_rankK.U ), [ setup.n_F p.K ] ) && ...
    isequal( size( ref.X_ref_rankK.V ), [ setup.n_F p.K ] ) && ...
    isequal( size( ref.X_ref_rankK.S ), [ p.K p.K ] ) && ...
    isscalar( ref.F_ref_rankK ) && isfinite( ref.F_ref_rankK ) && ref.F_ref_rankK~=0, ...
    'ConvergenceBehavior:Reference', 'Reference does not match the selected problem: %s.', ref_file );
ref.file_path = ref_file;
end

function [ X, info, options ] = refineAllenCahnReference( setup, X0, epsilon, options )

% Anchor the energy evaluation and precondition the thin tangent factors.
problem = setup.pb_F;
h2 = ( setup.n_F-1 )^(-2);
Ah = setup.Precomputed( end ).Ah( 2:end-1, 2:end-1 );
D = decomposition( epsilon*Ah + h2*speye( size( Ah, 1 ) ), 'chol' );
problem.cost = @( Y ) -setup.pb_F.stable_costdiff( X0, Y );
problem.precon = @( Y, G ) preconditionAllenCahnTangent( problem.M, Y, G, D, h2 );
options.maxinner = 300;
options.rho_regularization = 0;
[ X, ~, info ] = trustregions( problem, X0, options );
% Reorthogonalize the interior factors and restore exact zero boundary rows.
X = computeReferenceSolution( setup.pb_F, X, struct( 'maxiter', 0, 'verbosity', 0 ) );
g = setup.pb_F.rgrad( X );
gradnorm = setup.pb_F.M.norm( X, g );
assert( isfinite( gradnorm ) && gradnorm<=1e-12 && all( diag( X.S )>0 ) && ...
    ~any( X.U( [ 1 end ], : ), 'all' ) && ~any( X.V( [ 1 end ], : ), 'all' ), ...
    'ConvergenceBehavior:Reference', ...
    'Allen-Cahn rank reference failed validation (gradient %.8e).', gradnorm );
end

function [ G ] = preconditionAllenCahnTangent( M, X, G, D, h2 )

G.M = G.M/h2;
G.Up( 2:end-1, : ) = D\G.Up( 2:end-1, : );
G.Vp( 2:end-1, : ) = D\G.Vp( 2:end-1, : );
G = M.tangent( X, G );
end

function [ output_file, singular_values_dual_axis_output_file ] = plotTrace( t, trace_file, plot_dir, stem, problem_type, figure_visible, figure_outer_position, legend_location, legend_inset, legend_font_size, legend_show_coarse_stopping )

% function [ output_file, singular_values_dual_axis_output_file ] = plotTrace( t, trace_file, plot_dir, stem, problem_type, figure_visible, figure_outer_position, legend_location, legend_inset, legend_font_size, legend_show_coarse_stopping )
% Purpose: Plots relative objective error and absolute gradient histories with
%          smoothing steps, then plots the singular values and exports the selected views.
% Created:     Not recorded
% Last change: 2026.11.06

options_plot;
n = t.output.iter;
assert( t.schema_version==1 && n==numel( t.smoothing.pre ) && ...
    n==numel( t.smoothing.post ) && n==numel( t.smoothing.pre_cost ) && ...
    n==numel( t.smoothing.post_cost ) && numel( t.outer.cost )==n+1 && ...
    numel( t.outer.gradnorm )==n+1 && all( isfinite( t.outer.cost ) ) && ...
    all( isfinite( t.outer.gradnorm ) ) && all( t.outer.gradnorm>=0 ) && ...
    isscalar( t.F_ref_rankK ) && isfinite( t.F_ref_rankK ) && t.F_ref_rankK~=0, ...
    'ConvergenceBehavior:Schema', 'Unexpected trace data.' );

% Spread fine-level accepted smoothing steps within each outer cycle.
xpre = [ ];
ypre_cost = [ ];
ypre_grad = [ ];
xpost = [ ];
ypost_cost = [ ];
ypost_grad = [ ];
for k = 1:n
    np = numel( t.smoothing.pre{k} );
    nq = numel( t.smoothing.post{k} );
    assert( np<=t.pre.maxiter && nq<=t.post.maxiter && ...
        numel( t.smoothing.pre_cost{k} )==np && ...
        numel( t.smoothing.post_cost{k} )==nq, ...
        'ConvergenceBehavior:Steps', 'Invalid smoothing trace in cycle %d.', k );
    if np>0
        xpre = [ xpre, k-1+( 1:np )/( t.pre.maxiter+t.post.maxiter+2 ) ]; %#ok<AGROW>
        ypre_cost = [ ypre_cost, t.smoothing.pre_cost{k} ]; %#ok<AGROW>
        ypre_grad = [ ypre_grad, t.smoothing.pre{k} ]; %#ok<AGROW>
    end
    if nq>0
        xpost = [ xpost, k-1+( t.pre.maxiter+1+( 1:nq ) )/ ...
            ( t.pre.maxiter+t.post.maxiter+2 ) ]; %#ok<AGROW>
        ypost_cost = [ ypost_cost, t.smoothing.post_cost{k} ]; %#ok<AGROW>
        ypost_grad = [ ypost_grad, t.smoothing.post{k} ]; %#ok<AGROW>
    end
end

err = @( f ) abs( f-t.F_ref_rankK )/abs( t.F_ref_rankK );
fig = figure( 'Color', 'w', 'Visible', figure_visible, ...
    'WindowStyle', 'normal', 'WindowState', 'normal' );
% Set the window bounds in normalized [left bottom width height] coordinates.
drawnow;
set( fig, 'Units', 'normalized', 'OuterPosition', figure_outer_position );
drawnow;
ax = axes( 'Parent', fig, 'Units', 'normalized', ...
    'Position', [ 0.18 0.12 0.77 0.83 ], 'PositionConstraint', 'innerposition' );
hold( ax, 'on' );
grid( ax, 'on' );
box( ax, 'on' );
ax.Toolbar.Visible = 'off';
pre_marker_size = 8;
post_marker_size = 8;
outer_marker_size = [ 11 10 ];
outer_line_width = 1.50;
err_marker_edge = 'k';
grad_marker_edge = 'k';
if n > 100
    % Retain every sample while avoiding thick overlapping black outlines.
    pre_marker_size = 4;
    post_marker_size = 4;
    outer_marker_size = [ 4 4 ];
    outer_line_width = 0.50;
    err_marker_edge = Orchid;
    grad_marker_edge = Sky;
end
gradient_tolerance = t.pars_RMAR1.tolgradnorm;
exponent = floor( log10( gradient_tolerance ) );
coefficient = gradient_tolerance/10^exponent;
tolerance_label = sprintf( '$%g\\times 10^{%d}$', coefficient, exponent );
if coefficient==1
    tolerance_label = sprintf( '$10^{%d}$', exponent );
end
yline( ax, gradient_tolerance, '--k', tolerance_label, 'Interpreter', 'latex', ...
    'LineWidth', 1.0, 'FontSize', legend_font_size, 'LabelHorizontalAlignment', 'left', ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off' );
hpre = semilogy( ax, xpre, positiveOnly( err( ypre_cost ) ), '.', ...
    'Color', Olive, 'LineWidth', 1.25, 'MarkerSize', pre_marker_size, ...
    'DisplayName', 'Presmoothing' );
semilogy( ax, xpre, positiveOnly( ypre_grad ), '.', ...
    'Color', Olive, 'LineWidth', 1.25, 'MarkerSize', pre_marker_size, ...
    'HandleVisibility', 'off' );
hpost = semilogy( ax, xpost, positiveOnly( err( ypost_cost ) ), 'x', ...
    'Color', Sand, 'LineWidth', 1.25, 'MarkerSize', post_marker_size, ...
    'DisplayName', 'Postsmoothing' );
semilogy( ax, xpost, positiveOnly( ypost_grad ), 'x', ...
    'Color', Sand, 'LineWidth', 1.25, 'MarkerSize', post_marker_size, ...
    'HandleVisibility', 'off' );
herr = semilogy( ax, 0:n, positiveOnly( err( t.outer.cost ) ), 's', ...
    'Color', err_marker_edge, 'MarkerFaceColor', Orchid, 'MarkerSize', outer_marker_size( 1 ), ...
    'LineWidth', outer_line_width, 'DisplayName', 'err-$f$' );
hgrad = semilogy( ax, 0:n, positiveOnly( t.outer.gradnorm ), 'o', ...
    'Color', grad_marker_edge, 'MarkerFaceColor', Sky, 'MarkerSize', outer_marker_size( 2 ), ...
    'LineWidth', outer_line_width, 'DisplayName', 'R-grad' );
set( ax, 'YScale', 'log', 'FontSize', 20 );
xlim( ax, [ 0 max( 1, n ) ] );
if n <= 50
    xticks( ax, 0:n );
else
    xticks( ax, 'auto' );
end
xlabel( ax, 'RMAR1 cycle $k$', 'FontSize', 22 );
ylabel( ax, 'err-$f$, \quad R-grad', 'FontSize', 22 );
all_y = [ err( t.outer.cost( : ) ); t.outer.gradnorm( : ); ...
    err( ypre_cost( : ) ); ypre_grad( : ); ...
    err( ypost_cost( : ) ); ypost_grad( : ); gradient_tolerance ];
all_y = all_y( isfinite( all_y ) & all_y>0 );
if isempty( all_y )
    all_y = [ eps 1 ];
end
y_limits = [ 10^floor( log10( min( all_y ) ) ), 10^ceil( log10( max( all_y ) ) ) ];
if y_limits( 1 )==y_limits( 2 )
    y_limits( 1 ) = y_limits( 1 )/10;
end
% Leave room below the tolerance line when no iterate reaches it.
y_limits( 1 ) = min( y_limits( 1 ), gradient_tolerance/2 );
ylim( ax, y_limits );
legend_ax = ax;
legend_handles = [ hpre, hpost, herr, hgrad ];
if legend_inset~=8
    % Keep automatic title layout while adjusting the legend's reference bounds.
    legend_ax = axes( 'Parent', fig, 'Visible', 'off', 'HandleVisibility', 'off', ...
        'HitTest', 'off', 'Units', 'points' );
    legend_handles = copyobj( legend_handles, legend_ax );
    set( legend_handles, 'XData', NaN, 'YData', NaN );
    fig.CurrentAxes = ax;
end
lgd = legend( legend_ax, legend_handles, ...
    'Location', legend_location, 'FontSize', legend_font_size );
plot_problem = getProblemPlotLabel( problem_type );
if strcmp( problem_type, 'SACE' ) && strcmp( saceForcing( t.pars_problem ), 'NPDE' )
    plot_problem = [ plot_problem ' (NPDE forcing)' ];
end
recorded = rmar1CoarseStopDefaults( t.pars_RMAR1 );
coarse_stop = recorded.coarse_stop;
legend_title = { sprintf( '%s, $r=%d$', plot_problem, t.pars_problem.K ), ...
    sprintf( '$\\ell_{\\mathrm{f}}=%d$, $\\ell_{\\mathrm{c}}=%d$', ...
        t.pars_ML.lev_finest, t.pars_ML.lev_coarsest ) };
accuracy_stopping = strcmp( coarse_stop.mode, 'accuracy' );
coarsest_solver = upper( char( coarse_stop.coarsest_solver ) );
if accuracy_stopping
    legend_title{end+1} = sprintf( '$\\theta^{\\ell - 1} = %s$', formatRMAR1ThetaLabel( coarse_stop.theta_H ) );
end
kappa_label = numericFilenameValue( recorded.kappa_H );
parts = strsplit( kappa_label, 'e' );
if numel( parts )==2
    kappa_label = sprintf( '%s\\times 10^{%d}', parts{1}, str2double( parts{2} ) );
end
legend_title{end+1} = sprintf( '$\\kappa_{\\ell - 1} = %s$', kappa_label );
legend_title{end+1} = sprintf( 'pre/post steps: %d/%d', t.pre.maxiter, t.post.maxiter );
spectral_legend_title = { [ legend_title{1}, ',\enspace{}', legend_title{2} ], ...
    strjoin( legend_title( 3:end ), ', \\quad ' ) };
if strcmp( problem_type, 'SACE' )
    epsilon_title = sprintf( '$\\epsilon = %g$', t.pars_problem.epsilon );
    legend_title{1} = sprintf( '\\quad{}%s, %s\\quad{}', legend_title{1}, epsilon_title );
    spectral_legend_title{1} = [ spectral_legend_title{1}, ',\enspace{}', epsilon_title ];
end
if accuracy_stopping
    coarse_parameters_title = [ legend_title{3}, ',\enspace{}', legend_title{4} ];
    spectral_legend_title{2} = [ coarse_parameters_title, ',\enspace{}', legend_title{5} ];
    legend_title{3} = [ '\quad{}', coarse_parameters_title, '\quad{}' ];
    legend_title( 4 ) = [];
end
if legend_show_coarse_stopping || ~accuracy_stopping || ~strcmp( coarsest_solver, 'RAR1' )
    stopping_title = sprintf( '%s, %s stopping', coarsest_solver, coarse_stop.mode );
    if accuracy_stopping
        stopping_title = coarsest_solver;
    end
    legend_title = [ legend_title( 1:2 ), { [ '\quad{}', stopping_title, '\quad{}' ] }, legend_title( 3:end ) ];
    spectral_legend_title = { spectral_legend_title{1}, stopping_title, spectral_legend_title{2} };
else
    legend_title{end} = [ '\quad{}', legend_title{end}, '\quad{}' ];
end
lgd.Title.String = legend_title;
lgd.Title.Interpreter = 'latex';
lgd.Title.FontSize = legend_font_size;
lgd.Location = legend_location;
drawnow;
set( fig, 'UserData', struct( 'source_file', trace_file ) );

if ~exist( plot_dir, 'dir' )
    mkdir( plot_dir );
end
% Apply the requested bounds after layout.
set( fig, 'Units', 'normalized', 'OuterPosition', figure_outer_position );
drawnow;
positionLegend( legend_ax, ax, legend_inset );
drawnow;
% Use the manuscript convergence filename and portrait size.
convergence_stem = stem;
if any( strcmp( problem_type, {'LYAP', 'NPDE'} ) )
    convergence_stem = strrep( convergence_stem, '_arcCoarseStart', '_coarseStart' );
end
output_file = fullfile( plot_dir, [ convergence_stem '.pdf' ] );
set( fig, 'Units', 'points' );
fig_position = fig.Position;
fig.Position = [ fig_position( 1:2 ) 486 553 ];
drawnow;
positionLegend( legend_ax, ax, legend_inset );
set( fig, 'PaperUnits', 'points', 'PaperSize', [ 486 553 ], ...
    'PaperPositionMode', 'manual', 'PaperPosition', [ 0 0 486 553 ] );
print( fig, output_file, '-dpdf', '-vector' );
set( fig, 'Units', 'normalized', 'OuterPosition', figure_outer_position );
drawnow;
positionLegend( legend_ax, ax, legend_inset );
drawnow;
fprintf( 'Saved %s\n', output_file );
singular_values_dual_axis_output_file = '';
if ~all( isfield( t.outer, {'sigma_max', 'sigma_min'} ) )
    warning( 'ConvergenceBehavior:MissingSingularValues', ...
        'Saved trace has no outer singular values. Run with config.execution = ''compute'' once to record them.' );
    return
end
assert( numel( t.outer.sigma_max )==n+1 && numel( t.outer.sigma_min )==n+1 && ...
    all( isfinite( t.outer.sigma_max ) ) && all( isfinite( t.outer.sigma_min ) ) && ...
    all( t.outer.sigma_min>=0 ) && all( t.outer.sigma_max>=t.outer.sigma_min ), ...
    'ConvergenceBehavior:SingularValues', 'Invalid outer singular-value history.' );
singular_values_dual_axis_output_file = plotSingularValuesDualAxis( t, trace_file, plot_dir, stem, ...
    figure_visible, figure_outer_position, legend_font_size, spectral_legend_title );
end

function [ output_file ] = plotSingularValuesDualAxis( t, trace_file, plot_dir, stem, figure_visible, figure_outer_position, legend_font_size, legend_title )

% function [ output_file ] = plotSingularValuesDualAxis( t, trace_file, plot_dir, stem, figure_visible, figure_outer_position, legend_font_size, legend_title )
% Purpose: Plots both extreme singular values against the outer iteration on
%          one plot, with separate left/right linear y-axes and LaTeX labels.
% Created:     2026.11.06
% Last change: 2026.11.06

options_plot;
n = t.output.iter;
fig = figure( 'Color', 'w', 'Visible', figure_visible, ...
    'WindowStyle', 'normal', 'WindowState', 'normal' );
drawnow;
set( fig, 'Units', 'normalized', 'OuterPosition', figure_outer_position );
drawnow;
ax = axes( 'Parent', fig, 'Units', 'normalized', ...
    'Position', [ 0.17 0.10 0.66 0.72 ], 'PositionConstraint', 'innerposition' );
h = gobjects( 1, 2 );
spectra = { t.outer.sigma_max, t.outer.sigma_min };
labels = { '$\sigma_{\max}(X_k)$', '$\sigma_{\min}(X_k)$' };
sides = { 'left', 'right' };
styles = { '-s', '-o' };
colors = { Orchid, Sky };
marker_stride = max( 1, ceil( ( n+1 )/40 ) );
marker_indices = unique( [ 1:marker_stride:n+1, n+1 ] );
for k = 1:2
    yyaxis( ax, sides{k} );
    hold( ax, 'on' );
    h( k ) = plot( ax, 0:n, spectra{k}, styles{k}, ...
        'Color', colors{k}, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', colors{k}, ...
        'MarkerSize', 8, 'MarkerIndices', marker_indices, 'LineWidth', 1.50, ...
        'DisplayName', labels{k} );
    set( ax, 'YScale', 'linear', 'FontSize', 20 );
    ax.YAxis( k ).Exponent = 0;
    ax.YAxis( k ).Color = 0.8*colors{k};
    ylabel( ax, labels{k}, 'FontSize', 22 );
    lower = min( spectra{k} );
    upper = max( spectra{k} );
    if k==2 && upper > 0 && upper < 1e-2
        ax.YAxis( k ).Exponent = floor( log10( upper ) );
    end
    padding = 0.08*( upper-lower );
    if upper-lower<=100*eps( max( 1, upper ) )
        padding = 0.01*max( 1, upper );
    end
    ylim( ax, [ max( 0, lower-padding ), upper+padding ] );
end
yyaxis( ax, 'left' );
grid( ax, 'on' );
box( ax, 'on' );
ax.Toolbar.Visible = 'off';
x_padding = 0.02*max( 1, n );
xlim( ax, [ -x_padding max( 1, n )+x_padding ] );
if n <= 10
    xticks( ax, 0:n );
elseif n <= 50
    xticks( ax, 0:5:n );
else
    xticks( ax, 'auto' );
end
xlabel( ax, 'RMAR1 cycle $k$', 'FontSize', 22 );

legend_font_size = legend_font_size + 2;
lgd = legend( ax, h, { [ labels{1} '\quad{}' ], labels{2} }, ...
    'Orientation', 'horizontal', 'FontSize', legend_font_size, 'Box', 'off' );
lgd.Location = 'northoutside';
lgd.Title.String = legend_title;
lgd.Title.Interpreter = 'latex';
lgd.Title.FontSize = legend_font_size;
drawnow;
set( fig, 'UserData', struct( 'source_file', trace_file, 'plot', 'singular_values_dual_axis' ) );

output_file = fullfile( plot_dir, [ stem '_singularValuesDualAxis.pdf' ] );
set( fig, 'Units', 'normalized', 'OuterPosition', figure_outer_position );
drawnow;
% Keep the original portrait PDF size independent of screen or batch layout.
set( fig, 'Units', 'points' );
fig_position = fig.Position;
fig.Position = [ fig_position( 1:2 ) 516 581 ];
drawnow;
ax.Position = [ 0.17 0.10 0.66 0.72 ];
drawnow;
set( fig, 'PaperUnits', 'points', 'PaperSize', [ 516 581 ], ...
    'PaperPositionMode', 'manual', 'PaperPosition', [ 0 0 516 581 ] );
print( fig, output_file, '-dpdf', '-vector' );
set( fig, 'Units', 'normalized', 'OuterPosition', figure_outer_position );
drawnow;
fprintf( 'Saved %s\n', output_file );
end

function positionLegend( legend_ax, ax, inset )

% function positionLegend( legend_ax, ax, inset )
% Purpose: Insets the legend reference axes, preserving automatic corner and
%          multiline-title placement. The default uses the plot axes directly.
% Created:     2026.10.30
% Last change: 2026.10.30

if legend_ax==ax
    return;
end
original_units = ax.Units;
ax.Units = 'points';
position = ax.Position;
ax.Units = original_units;
ax.PositionConstraint = 'innerposition';
% Automatic corner placement already supplies a nominal eight-point gap.
delta = inset-8;
position = position+[ delta delta -2*delta -2*delta ];
assert( all( position( 3:4 )>0 ), 'ConvergenceBehavior:LegendInset', ...
    'The legend inset is too large for the current axes size.' );
legend_ax.Units = 'points';
legend_ax.Position = position;
legend_ax.Units = 'normalized';
end

function [ y ] = positiveOnly( y )

% function [ y ] = positiveOnly( y )
% Purpose: Replaces nonfinite and nonpositive values with NaN so they are omitted
%          from logarithmic plots.
% Created:     Not recorded
% Last change: 2026.10.30

y( ~isfinite( y ) | y<=0 ) = NaN;
end

function [ config ] = mergeConfiguration( config, overrides )

% function [ config ] = mergeConfiguration( config, overrides )
% Purpose: Recursively applies configuration overrides while rejecting unknown
%          fields and preserving unspecified settings.
% Created:     2026.10.30
% Last change: 2026.10.30

assert( isstruct( overrides ) && isscalar( overrides ), ...
    'ConvergenceBehavior:Overrides', 'Overrides must be a scalar structure.' );
names = fieldnames( overrides );
for j = 1:numel( names )
    name = names{j};
    assert( isfield( config, name ), 'ConvergenceBehavior:Override', ...
        'Unknown configuration field: %s.', name );
    if isstruct( config.( name ) ) && isstruct( overrides.( name ) ) && ...
            ~isempty( fieldnames( config.( name ) ) )
        config.( name ) = mergeConfiguration( config.( name ), overrides.( name ) );
    else
        config.( name ) = overrides.( name );
    end
end
end

function restoreSession( old_path, old_rng, old_dir, old_threads )

% function restoreSession( old_path, old_rng, old_dir, old_threads )
% Purpose: Restores the MATLAB path, random-number state, current directory, and
%          computational thread limit.
% Created:     Not recorded
% Last change: 2026.10.30

path( old_path );
rng( old_rng );
cd( old_dir );
maxNumCompThreads( old_threads );
end
