function [ comparison ] = Driver_Comparison_RAR1_RMAR1( settings )

% function [ comparison ] = Driver_Comparison_RAR1_RMAR1( settings )
% Purpose: Compares RAR1 and RMAR1 on the same fixed-rank problem and initial
%          point, and saves their convergence histories and plots.
% Created:     Not recorded
% Last change: 2026.11.02

%   Oct 26, 2026:
%       Staged MAT results before replacing existing result files.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

%   lyap = Driver_Comparison_RAR1_RMAR1('LYAP');
%   npde = Driver_Comparison_RAR1_RMAR1('NPDE');
%   comparison = Driver_Comparison_RAR1_RMAR1(struct( ...
%       'problem_type','NPDE','lambda',10,'lev_finest',10, ...
%       'maxiter',50,'figure_visible','off'));
%
% Defaults: LYAP, levels 10 -> 4, K=5, ortho_ao, seed=1, absolute gradient
% tolerance 1e-6, maxiter=100 per method, and smoothing 10/5. NPDE uses lambda=10.
% RMAR1 uses RAR1 on the coarsest grid and accuracy stopping with theta_H=0.02.
% Both methods solve the same physical problem from the same initial point.
% F_star is the objective value at a validated stationary point of rank K.
%
% Pass 'LYAP', 'NPDE' or a settings structure. Optional settings: problem_type,
% lambda (NPDE only), lev_finest, lev_coarsest, K, retr_type, seed, X0,
% maxiter, tolgradnorm, rar1_maxiter, rmar1_maxiter, presmooth, postsmooth,
% coarse_maxiter, rar1_options, rmar1_parameters, run_order, match_rmar1_wall_time,
% reference_file, result_directory, plot_directory, figure_visible, verbosity.
% maxiter is the common budget; optional rar1_maxiter/rmar1_maxiter override it
% for asymmetric experiments. Use rar1_maxiter=Inf to remove the trial cap.
% rar1_options/rmar1_parameters override algorithm
% parameters; these budgets and the common tolerance take precedence.
% match_rmar1_wall_time runs RMAR1 first and sets RAR1's time limit to the
% measured RMAR1 wall time, with no RAR1 iteration cap.
% The comparison computes its default rank-K reference when needed.
% Set reference_file to use an existing reference.
%
% Saves raw histories, settings, solutions and reference diagnostics in MAT;
% exports iteration and runtime plots as vector PDFs. Replot with
% Driver_Plot_RAR1_RMAR1(comparison.files.result_mat).
% Iterations represent different work. Timings are a single sequential run,
% include solver bookkeeping, and exclude setup/reference/save/plot work.
% Uses one computation thread, as in the MeshStudy drivers; the caller's
% directory, MATLAB path, RNG state and thread setting are restored on exit.

root = fileparts( mfilename( 'fullpath' ) );
if nargin < 1
    settings = struct( );
end
if ischar( settings ) || ( isstring( settings ) && isscalar( settings ) )
    settings = struct( 'problem_type', settings );
end
settings = comparisonSettings( settings, root );
reference_file = settings.reference_file;
if isempty( reference_file )
    lambda_tag = '';
    if ~strcmp( settings.problem_type, 'LYAP' )
        lambda_tag = sprintf( '_lambda_%g', settings.lambda );
    end
    reference_file = fullfile( root, 'reference_solutions', sprintf( ...
        '%s_Xref_rankK_lev_%d_K%d%s.mat', ...
        settings.problem_type, settings.lev_finest, settings.K, lambda_tag ) );
end
assert( isempty( settings.reference_file ) || isfile( reference_file ), ...
    'Comparison:MissingReference', 'Missing user-supplied rank-K reference: %s.', reference_file );
saved_path = path;
saved_rng = rng;
saved_directory = pwd;
saved_threads = maxNumCompThreads( 1 );
session_guard = onCleanup( @( ) restoreSession( ...
    saved_path, saved_rng, saved_directory, saved_threads ) );
cd( root );
setupRMLARPath( root );
assert( strcmpi( which( 'rar1' ), fullfile( root, 'utils_RMLAR', 'rar1.m' ) ), ...
    'Comparison:WrongSolver', 'The current utils_RMLAR/rar1.m must be selected.' );
assert( strcmpi( which( 'arc_modified' ), fullfile( root, 'manopt_adapters', 'arc_modified.m' ) ) && ...
    strcmpi( which( 'fixedrankembeddedfactory_modified' ), fullfile( root, 'manopt_adapters', 'fixedrankembeddedfactory_modified.m' ) ), ...
    'Comparison:WrongManopt', 'Use the modified solver and factory in manopt_adapters.' );

pars_problem = struct( 'problem_type', settings.problem_type, 'lambda', settings.lambda, ...
    'K', settings.K, 'retr_type', settings.retr_type );
pars_ML = struct( 'lev_finest', settings.lev_finest, ...
    'lev_coarsest', settings.lev_coarsest, 'sigma', 1/2 );
pars_RMAR1 = struct( 'kappa_H', 0.1, 'tol_coarse_gradient', 0, 'gamma', 1, ...
    'lambda_0', 1e-4, 'eta_1', 0.25, 'eta_2', 0.70, 'gamma_1', 0.85, 'gamma_2', 0.3, 'gamma_3', 3, ...
    'lambda_min', 1e-6, 'reject_max', 50, 'max_reject_recursive', 20, ...
    'verbosity', 0 );
pars_RMAR1.coarse_stop = struct( 'mode', 'accuracy', 'theta_H', 0.02, ...
    'max_inner_cycles', Inf, 'max_arc_iterations', Inf, ...
    'max_rar1_iterations', Inf, 'inner_maxtime', Inf, ...
    'min_core_rcond', 0, 'chart_relative_radius', Inf, ...
    'coarsest_solver', 'RAR1', 'fixed_coarsest_iterations', 1, ...
    'rar1_options', struct( ), 'chart_failure_policy', 'reject', ...
    'use_stable_models', true );
if isfield( settings.rmar1_parameters, 'coarse_stop' )
    settings.rmar1_parameters.coarse_stop = overrideFields( ...
        pars_RMAR1.coarse_stop, settings.rmar1_parameters.coarse_stop );
end
pars_RMAR1 = overrideFields( pars_RMAR1, settings.rmar1_parameters );
pars_RMAR1.maxiter = settings.rmar1_maxiter;
pars_RMAR1.tolgradnorm = settings.tolgradnorm;
pars_RMAR1 = rmar1CoarseStopDefaults( pars_RMAR1 );
rar1_options = overrideFields( struct( 'verbosity', 0 ), settings.rar1_options );
rar1_options.maxiter = settings.rar1_maxiter;
rar1_options.tolgradnorm = settings.tolgradnorm;
if settings.match_rmar1_wall_time
    rar1_options.use_wall_clock = true;
end
pre_options = struct( 'maxiter', settings.presmooth, 'minstepsize', 1e-10, ...
    'tolgradnorm', 1e-12, 'verbosity', 0 );
post_options = pre_options;
post_options.maxiter = settings.postsmooth;
coarse_options = struct( 'maxiter', settings.coarse_maxiter, ...
    'tolgradnorm', 1e-12, 'verbosity', 0 ); % Keep ARC's default theta.

rng( settings.seed, 'twister' );
if settings.verbosity > 0
    fprintf( 'Preparing %s hierarchy and shared initial point...\n', settings.problem_type );
end
setup = prepareRMAR1RMGLSCase( pars_problem, pars_ML, pars_RMAR1, [ ] );
initialization = struct( 'method', 'user-supplied initial point' );
if isempty( settings.X0 )
    initialization_options = struct( 'maxiter', 100, 'tolgradnorm', 1e-8, 'verbosity', 0 );
    [ X0, initialization ] = rmar1CoarseInitialization( ...
        setup.hierarchy, settings.K, initialization_options, 1 );
else
    X0 = settings.X0;
end
validatePoint( X0, setup.n_F, settings.K, 'initial point' );
pb_F = setup.pb_F;
initial_cost = pb_F.cost( X0 );
initial_grad = pb_F.rgrad( X0 );
initial_gradnorm = pb_F.M.norm( X0, initial_grad );
assert( isfinite( initial_cost ) && isfinite( initial_gradnorm ) && initial_gradnorm > 0, ...
    'Comparison:InitialValue', 'Need finite initial diagnostics and ||g_0|| > 0.' );
rng( settings.seed, 'twister' );
solver_rng = rng;

if settings.verbosity > 0
    fprintf( '%s comparison: levels %d -> %d, n=%d, K=%d, seed=%d.\n', ...
        settings.problem_type, settings.lev_finest, settings.lev_coarsest, ...
        setup.n_F, settings.K, settings.seed );
    if ~strcmp( settings.problem_type, 'LYAP' )
        fprintf( '%s lambda = %g.\n', settings.problem_type, settings.lambda );
    end
    fprintf( 'Shared ||g_0|| = %.8e; stopping tolerance = %.1e.\n', ...
        initial_gradnorm, settings.tolgradnorm );
end
methods = {'RAR1', 'RMAR1'};
if strcmp( settings.run_order, 'rmar1_then_rar1' )
    methods = fliplr( methods );
end
for imethod = 1:numel( methods )
    rng( solver_rng );
    if settings.verbosity > 0
        fprintf( 'Running %s...\n', methods{imethod} );
    end
    if settings.match_rmar1_wall_time && strcmp( methods{imethod}, 'RAR1' )
        rar1_options.maxtime = time_rmar1;
    end
    solver_clock = tic;
    if strcmp( methods{imethod}, 'RAR1' )
        [ X_rar1, F_rar1, info_rar1, resolved_rar1_options ] = rar1( pb_F, X0, rar1_options );
        time_rar1 = toc( solver_clock );
    else
        [ X_rmar1, stat_rmar1, outer_rmar1, diagnostics_rmar1, output_rmar1 ] = ...
            runRMAR1CoarseStartBenchmark( X0, setup.hierarchy, ...
            pre_options, post_options, coarse_options, pars_RMAR1 );
        time_rmar1 = toc( solver_clock );
    end
    if settings.verbosity > 0
        fprintf( '%s completed in %.3f s.\n', methods{imethod}, toc( solver_clock ) );
    end
end

validatePoint( X_rar1, setup.n_F, settings.K, 'RAR1 final point' );
validatePoint( X_rmar1, setup.n_F, settings.K, 'RMAR1 final point' );
history_rar1 = struct( 'iteration', [ info_rar1.iter ], 'cost', [ info_rar1.cost ], ...
    'gradnorm', [ info_rar1.gradnorm ], 'time', [ info_rar1.time ] );
history_rar1.time( 1 ) = 0;
if numel( history_rar1.time ) > 1
    history_rar1.time( end ) = time_rar1;
end
history_rmar1 = outer_rmar1;
if numel( history_rmar1.time ) > 1
    history_rmar1.time( end ) = time_rmar1;
end
assertSharedStart( history_rar1, history_rmar1, initial_cost, initial_gradnorm );

% Prepare any missing reference after both timed solves.
% Load the thin factors and recompute the diagnostics for the current problem.
if settings.verbosity > 0
    fprintf( 'Loading and validating reference: %s\n', reference_file );
end
reference_clock = tic;
reference_info = [ ];
reference_metadata = struct( );
if ~isfile( reference_file )
    [ data, reference_info ] = makeRankKReference( pb_F, X_rmar1, pars_problem, pars_ML );
    if ~isfolder( fileparts( reference_file ) )
        mkdir( fileparts( reference_file ) );
    end
    saveRMLARMat( reference_file, data );
end
stored_variables = whos( '-file', reference_file );
variable_names = {'X_ref_rankK'};
if any( strcmp( {stored_variables.name}, 'reference_info' ) )
    variable_names{end+1} = 'reference_info';
end
data = load( reference_file, variable_names{:} );
assert( isfield( data, 'X_ref_rankK' ), 'Comparison:ReferenceSchema', ...
    'Missing X_ref_rankK in %s.', reference_file );
if isfield( data, 'reference_info' )
    reference_metadata = data.reference_info;
    validateReferenceMetadata( reference_metadata, pars_problem, pars_ML );
end
X_reference = data.X_ref_rankK;
reference_kind = 'loaded rank-K stationary reference';
boundary_reference = validatePoint( X_reference, setup.n_F, settings.K, 'rank-K reference' );
reference_cost = pb_F.cost( X_reference );
reference_grad = pb_F.rgrad( X_reference );
reference_gradnorm = pb_F.M.norm( X_reference, reference_grad );
assert( isfinite( reference_cost ) && reference_cost ~= 0 && ...
    isfinite( reference_gradnorm ) && reference_gradnorm >= 0 && reference_gradnorm <= 1e-12, ...
    'Comparison:InaccurateReference', ...
    'Reference rejected: cost=%+.16e, ||g_ref||=%.8e (required <=1e-12).', ...
    reference_cost, reference_gradnorm );
reference_seconds = toc( reference_clock );

comparison.schema_version = 1;
comparison.created = char( datetime( 'now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss' ) );
comparison.matlab_version = version;
comparison.settings = settings;
comparison.problem = pars_problem;
comparison.problem.n = setup.n_F;
comparison.levels = pars_ML;
comparison.initial = struct( 'point', X0, 'cost', initial_cost, ...
    'gradnorm', initial_gradnorm, 'solver_rng', solver_rng );
comparison.initial.initialization = initialization;
comparison.reference = struct( 'cost', reference_cost, 'gradnorm', reference_gradnorm, ...
    'point', X_reference, 'path', reference_file, 'kind', reference_kind, ...
    'boundary_norm', boundary_reference, 'setup_seconds', reference_seconds, ...
    'arc_info', reference_info, 'metadata', reference_metadata, 'acceptance_tolerance', 1e-12 );
comparison.rar1 = struct( 'solution', X_rar1, 'cost', F_rar1, ...
    'info', info_rar1, 'options', resolved_rar1_options, 'history', history_rar1, ...
    'wall_seconds', time_rar1 );
comparison.rmar1 = struct( 'solution', X_rmar1, 'stat', stat_rmar1, ...
    'diagnostics', diagnostics_rmar1, 'output', output_rmar1, ...
    'parameters', pars_RMAR1, 'pre_options', pre_options, 'post_options', post_options, ...
    'coarse_options', coarse_options, 'history', history_rmar1, 'wall_seconds', time_rmar1 );
comparison.timing_note = [ 'Single sequential run; setup, reference, saving and plotting excluded. ' ...
    'RAR1 iterations count attempts (including rejections); RMAR1 iterations count complete cycles. ' ...
    'k=0 is plotted at t=0 for both methods; final times include complete solver calls. ' ...
    'Intermediate RMAR1 times use production outer checkpoints just before final cost/gradient evaluation. ' ...
    'Run order and JIT overhead can affect timings.' ];
source_names = {'rmar1CoarseInitialization', 'rar1', 'runRMAR1CoarseStartBenchmark', 'RMAR1_cycle_persistentLambda', ...
    'rmar1Smooth', 'rmar1RAR1', 'arc_modified', 'fixedrankembeddedfactory_modified', ...
    'RMAR1_cycle_stableModels', 'buildCoarseModelStable', ...
    'rmar1SolveCoarseWithStop', 'rmar1CoarseStopStatus', ...
    'rmar1CoarseStopDefaults', 'rmar1AppendCoherentTerm'};
for isource = 1:numel( source_names )
    comparison.sources.( source_names{isource} ) = which( source_names{isource} );
end

if exist( settings.result_directory, 'dir' ) ~= 7
    mkdir( settings.result_directory );
end
if exist( settings.plot_directory, 'dir' ) ~= 7
    mkdir( settings.plot_directory );
end
lambda_tag = '';
if ~strcmp( settings.problem_type, 'LYAP' )
    lambda_tag = [ '_lambda_', strrep( sprintf( '%g', settings.lambda ), '.', 'p' ) ];
end
result_stem = [ 'Comparison_RAR1_RMAR1_', settings.problem_type, lambda_tag ];
stem = [ result_stem, '_', ...
    char( datetime( 'now', 'Format', 'yyyyMMdd_HHmmssSSS' ) ) ];
comparison.files.result_mat = fullfile( settings.result_directory, [ stem, '.mat' ] );
comparison.files.plot_stem = fullfile( settings.plot_directory, sprintf( ...
    '%s_pre%d_post%d', result_stem, pre_options.maxiter, post_options.maxiter ) );
assert( exist( comparison.files.result_mat, 'file' ) ~= 2, ...
    'Comparison:OutputExists', 'Refusing to overwrite an existing comparison.' );
if settings.verbosity > 0
    fprintf( 'Saving solver results: %s\n', comparison.files.result_mat );
end
saveRMLARMat( comparison.files.result_mat, struct( 'comparison', comparison ) ); % Preserve results even if graphics fail.
if settings.verbosity > 0
    fprintf( 'Exporting comparison PDF...\n' );
end
comparison.files.plots = plotComparisonRAR1RMAR1( ...
    comparison, comparison.files.plot_stem, settings.figure_visible );
saveRMLARMat( comparison.files.result_mat, struct( 'comparison', comparison ) );

if settings.verbosity > 0
    fprintf( '\nValidated rank-K reference: F*=%+.16e, ||g_ref||=%.3e.\n', ...
        reference_cost, reference_gradnorm );
    fprintf( 'RAR1 : %3d attempts, ||g||=%.3e, %.3f s, %s.\n', ...
        info_rar1( end ).iter, info_rar1( end ).gradnorm, time_rar1, info_rar1( end ).status );
    fprintf( 'RMAR1: %3d cycles,   ||g||=%.3e, %.3f s, %s.\n', ...
        output_rmar1.iter, output_rmar1.gradnorm, time_rmar1, output_rmar1.stop_reason );
    fprintf( 'Results: %s\nIteration plot: %s\n', ...
        comparison.files.result_mat, comparison.files.plots.iteration_pdf );
    fprintf( 'Runtime PDF: %s\n', comparison.files.plots.runtime_pdf );
end
end

function [ reference, info ] = makeRankKReference( problem, X0, pars_problem, pars_ML )
options = struct( 'maxiter', 500, 'tolgradnorm', 1e-14, 'verbosity', 0 );
rng( 1, 'twister' );
[ X, cost, matrix, matrix_norm, info ] = computeReferenceSolution( problem, X0, options );
gradient = problem.rgrad( X );
gradnorm = problem.M.norm( X, gradient );
assert( isfinite( cost ) && cost~=0 && isfinite( gradnorm ) && gradnorm<=1e-12, ...
    'Comparison:InaccurateReference', 'Generated reference gradient %.8e exceeds the required tolerance.', gradnorm );
metadata = struct( 'problem_type', pars_problem.problem_type, 'lambda', pars_problem.lambda, ...
    'lev', pars_ML.lev_finest, 'n', size( X.U, 1 ), 'K', pars_problem.K, ...
    'retr_type', pars_problem.retr_type, 'rank_constrained', true, 'options_arc', options );
reference = struct( 'X_ref_rankK', X, 'F_ref_rankK', cost, 'X_ref_rankK_mat', matrix, ...
    'norm_X_ref_rankK', matrix_norm, 'gradnorm_ref_rankK', gradnorm, 'reference_info', metadata, 'info_arc', info );
end

function [ s ] = comparisonSettings( input, root )
assert( isstruct( input ) && isscalar( input ), 'Comparison:Settings', ...
    'Settings must be a scalar structure.' );
s = struct( 'problem_type', 'LYAP', 'lambda', 10, ...
    'lev_finest', 10, 'lev_coarsest', 4, 'K', 5, 'retr_type', 'ortho_ao', ...
    'seed', 1, 'X0', [ ], 'tolgradnorm', 1e-6, 'maxiter', 100, 'rar1_maxiter', [ ], 'rmar1_maxiter', [ ], ...
    'presmooth', 10, 'postsmooth', 5, 'coarse_maxiter', 1, 'rar1_options', struct( ), ...
    'rmar1_parameters', struct( ), 'run_order', 'rar1_then_rmar1', 'match_rmar1_wall_time', false, ...
    'reference_file', '', 'result_directory', fullfile( root, 'results' ), ...
    'plot_directory', fullfile( root, 'plots' ), 'figure_visible', 'on', 'verbosity', 1 );
unknown = setdiff( fieldnames( input ), fieldnames( s ) );
assert( isempty( unknown ), 'Comparison:Settings', ...
    'Unknown settings: %s.', strjoin( unknown, ', ' ) );
s = overrideFields( s, input );
addpath( fullfile( fileparts( mfilename( 'fullpath' ) ), 'utils_RMLAR' ) );
s.problem_type = normalizeProblemType( s.problem_type );
validateattributes( s.lambda, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
if isempty( s.rar1_maxiter )
    s.rar1_maxiter = s.maxiter;
end
if isempty( s.rmar1_maxiter )
    s.rmar1_maxiter = s.maxiter;
end
integers = {'lev_finest', 'lev_coarsest', 'K', 'seed', 'maxiter', ...
    'rmar1_maxiter', 'presmooth', 'postsmooth', 'coarse_maxiter', 'verbosity'};
for i = 1:numel( integers )
    validateattributes( s.( integers{i} ), {'numeric'}, ...
        {'scalar', 'real', 'finite', 'integer', 'nonnegative'}, mfilename, integers{i} );
end
validateattributes( s.match_rmar1_wall_time, {'logical'}, {'scalar'} );
if s.match_rmar1_wall_time
    s.run_order = 'rmar1_then_rar1';
    s.rar1_maxiter = Inf;
elseif ~isequal( s.rar1_maxiter, Inf )
    validateattributes( s.rar1_maxiter, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'nonnegative'} );
end
assert( s.lev_coarsest >= 1 && s.lev_finest > s.lev_coarsest && ...
    s.K >= 1 && s.K <= 2^s.lev_coarsest-1, 'Comparison:Dimensions', ...
    'Need at least two levels and K <= the coarsest interior dimension.' );
validateattributes( s.tolgradnorm, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
s.retr_type = validatestring( s.retr_type, {'ortho_ao', 'metric'} );
s.figure_visible = validatestring( s.figure_visible, {'on', 'off'} );
s.run_order = validatestring( s.run_order, {'rar1_then_rmar1', 'rmar1_then_rar1'} );
assert( isstruct( s.rar1_options ) && isscalar( s.rar1_options ) && ...
    isstruct( s.rmar1_parameters ) && isscalar( s.rmar1_parameters ), ...
    'Comparison:Settings', 'Algorithm overrides must be scalar structures.' );
paths = {'reference_file', 'result_directory', 'plot_directory'};
for i = 1:numel( paths )
    name = paths{i};
    assert( ischar( s.( name ) ) || ( isstring( s.( name ) ) && isscalar( s.( name ) ) ), ...
        'Comparison:Settings', '%s must be a path string.', name );
    s.( name ) = char( s.( name ) );
    if isempty( s.( name ) )
        assert( strcmp( name, 'reference_file' ), 'Comparison:Settings', 'Output paths cannot be empty.' );
    elseif isempty( regexp( s.( name ), '^([A-Za-z]:[\\/]|\\\\|/)', 'once' ) )
        s.( name ) = fullfile( root, s.( name ) );
    end
end
end

function [ result ] = overrideFields( result, overrides )
names = fieldnames( overrides );
for i = 1:numel( names )
    result.( names{i} ) = overrides.( names{i} );
end
end

function validateReferenceMetadata( metadata, problem, levels )
assert( isstruct( metadata ) && isscalar( metadata ), 'Comparison:ReferenceMetadata', ...
    'Reference metadata must be a scalar structure.' );
expected = struct( 'problem_type', problem.problem_type, 'lev', levels.lev_finest, 'K', problem.K );
if ~strcmp( problem.problem_type, 'LYAP' )
    expected.lambda = problem.lambda;
end
names = fieldnames( expected );
for i = 1:numel( names )
    name = names{i};
    if ~isfield( metadata, name )
        continue;
    end % Older references can omit metadata.
    value = metadata.( name );
    if strcmp( name, 'problem_type' )
        matches = ( ischar( value ) || ( isstring( value ) && isscalar( value ) ) ) && ...
            strcmp( normalizeProblemType( value ), expected.( name ) );
    else
        matches = isnumeric( value ) && isreal( value ) && isscalar( value ) && ...
            isfinite( value ) && value == expected.( name );
    end
    assert( matches, 'Comparison:ReferenceMetadata', ...
        'Saved reference %s does not match the current problem.', name );
end
end

function [ boundary_norm ] = validatePoint( X, n, K, label )
assert( isstruct( X ) && isscalar( X ) && all( isfield( X, {'U', 'S', 'V'} ) ) && ...
    isequal( size( X.U ), [ n, K ] ) && isequal( size( X.V ), [ n, K ] ) && isequal( size( X.S ), [ K, K ] ), ...
    'Comparison:Point', 'Invalid factor dimensions for %s.', label );
factors = {X.U, X.S, X.V};
for i = 1:numel( factors )
    assert( isnumeric( factors{i} ) && isreal( factors{i} ) && all( isfinite( factors{i}( : ) ) ), ...
        'Comparison:Point', 'Nonfinite or nonreal factors for %s.', label );
end
assert( norm( X.U'*X.U-eye( K ), 'fro' ) <= 1e-8 && ...
    norm( X.V'*X.V-eye( K ), 'fro' ) <= 1e-8 && rank( X.S ) == K, ...
    'Comparison:Point', 'Need orthonormal factors of rank K for %s.', label );
boundary_rows = X.U( [ 1, end ], : )*X.S*X.V';
boundary_cols = X.U( 2:end-1, : )*X.S*X.V( [ 1, end ], : )';
boundary_norm = hypot( norm( boundary_rows, 'fro' ), norm( boundary_cols, 'fro' ) );
assert( boundary_norm <= 1e-12*max( 1, norm( X.S, 'fro' ) ), ...
    'Comparison:Boundary', 'Nonzero Dirichlet boundary for %s: %.8e.', label, boundary_norm );
end

function assertSharedStart( a, b, cost, gradnorm )
assert( abs( a.cost( 1 )-cost ) <= 32*eps( max( 1, abs( cost ) ) ) && ...
    abs( b.cost( 1 )-cost ) <= 32*eps( max( 1, abs( cost ) ) ) && ...
    abs( a.gradnorm( 1 )-gradnorm ) <= 32*eps( max( 1, gradnorm ) ) && ...
    abs( b.gradnorm( 1 )-gradnorm ) <= 32*eps( max( 1, gradnorm ) ), ...
    'Comparison:DifferentStart', 'Solver histories must use the same initial diagnostics.' );
end

function restoreSession( saved_path, saved_rng, saved_directory, saved_threads )
path( saved_path );
rng( saved_rng );
cd( saved_directory );
maxNumCompThreads( saved_threads );
end
