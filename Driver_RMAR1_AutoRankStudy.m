function [ files ] = Driver_RMAR1_AutoRankStudy( problem_type, config, startStage )

% Purpose: Runs the manuscript rank-adaptive experiment for LYAP or NPDE.
% The physical coarse ARC start is followed by fixed-work RMAR1 with warm
% recursive seeds and rank-one normal-gradient enrichment.

if nargin < 1 || isempty( problem_type )
    problem_type = 'LYAP';
end
if nargin < 2 || isempty( config )
    config = struct( );
end
if nargin < 3 || isempty( startStage )
    startStage = 1;
end
root = fileparts( mfilename( 'fullpath' ) );
old_path = path;
old_rng = rng;
old_dir = pwd;
old_threads = maxNumCompThreads( 1 );
cleanup = onCleanup( @( ) restoreSession( old_path, old_rng, old_dir, old_threads ) );
addpath( fullfile( root, 'utils_RMLAR' ) );
problem_type = normalizeProblemType( problem_type );
is_lyap = strcmp( problem_type, 'LYAP' );
assert( isstruct( config ) && isscalar( config ), 'RankStudy:Config', ...
    'Supply a scalar configuration struct.' );
assert( any( strcmp( problem_type, {'LYAP', 'NPDE'} ) ), ...
    'RankStudy:Problem', 'Choose LYAP or NPDE.' );
config.study_variant = 'warmFixedRAR1x10';
study = rmar1RankStudyOptions( config.study_variant );
initialization_solver = 'ARC';
config = setDefault( config, 'initial_rank', 5 );
config = setDefault( config, 'enrichment', struct( ) );
config = setDefault( config, 'rank_increment', 1 );
config = setDefault( config, 'max_rank', 15 );
config = setDefault( config, 'max_cycles_per_rank', 5000 );
config = setDefault( config, 'pre_smoothing_steps', 3 );
config = setDefault( config, 'post_smoothing_steps', 1 );
config = setDefault( config, 'min_cycles_per_rank', 8 );
config = setDefault( config, 'gradient_tolerance', 1e-8 );
config = setDefault( config, 'step_fraction', 1e-2 );
config = setDefault( config, 'patience', 7 );
config = setDefault( config, 'ambient_gradient_tolerance', 1e-10 );
if is_lyap
    config = setDefault( config, 'max_tangent_to_ambient_ratio', 0.2 );
end
config = setDefault( config, 'final_step_fraction', 2e-3 );
config = setDefault( config, 'final_patience', 3 );
tolgradnorm = 1e-12;
if isfield( config, 'tolgradnorm' )
    validateattributes( config.tolgradnorm, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
    tolgradnorm = config.tolgradnorm;
end
config.rank_strategy = 'absolute';
config.relative_gradient_fraction = 0.1;
config.final_gradient_tolerance = config.gradient_tolerance;
study.rank_strategy = config.rank_strategy;
study.relative_gradient_fraction = config.relative_gradient_fraction;
study.final_gradient_tolerance = config.final_gradient_tolerance;
config = setDefault( config, 'study_tag', 'arcConvergenceStartRank1' );
assert( ischar( config.study_tag ) && ~isempty( regexp( config.study_tag, '^[A-Za-z][A-Za-z0-9_]*$', 'once' ) ), ...
    'RankStudy:Tag', 'Use a simple alphanumeric study tag.' );
pars_ML.lev_finest = 10;
pars_ML.lev_coarsest = 4;
validateattributes( config.initial_rank, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, '<=', 2^pars_ML.lev_coarsest-1} );
validateattributes( config.rank_increment, {'numeric'}, ...
    {'scalar', 'integer', 'positive'} );
validateattributes( config.max_rank, {'numeric'}, ...
    {'scalar', 'integer', '>=', config.initial_rank, '<=', 2^pars_ML.lev_finest-1} );
validateattributes( config.max_cycles_per_rank, {'numeric'}, ...
    {'scalar', 'integer', 'positive'} );
validateattributes( config.min_cycles_per_rank, {'numeric'}, ...
    {'scalar', 'integer', 'positive', '<=', config.max_cycles_per_rank} );
validateattributes( config.patience, {'numeric'}, ...
    {'scalar', 'integer', 'positive'} );
validateattributes( config.gradient_tolerance, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'} );
validateattributes( config.step_fraction, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>', 0, '<', 1} );
validateattributes( config.ambient_gradient_tolerance, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'} );
if is_lyap
    validateattributes( config.max_tangent_to_ambient_ratio, {'numeric'}, ...
        {'scalar', 'real', 'finite', '>', 0, '<', 1} );
end
validateattributes( config.final_step_fraction, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>', 0, '<', config.step_fraction} );
validateattributes( config.final_patience, {'numeric'}, ...
    {'scalar', 'integer', 'positive'} );
validateattributes( startStage, {'numeric'}, ...
    {'scalar', 'integer', '>=', 1, ...
    '<=', numel( config.initial_rank:config.rank_increment:config.max_rank )} );
cd( root );
addpath( root );
setupRMLARPath( root );
result_dir = fullfile( root, 'results' );
if ~isfolder( result_dir )
    mkdir( result_dir );
end
model = getProblemModel( problem_type );
expected_arc = fullfile( root, 'manopt_adapters', 'arc_modified.m' );
[ ok, arc_file ] = fileattrib( expected_arc );
assert( ok && strcmpi( which( 'arc_modified' ), arc_file.Name ), ...
    'RankStudy:ARCPath', 'ARC must resolve to the release copy of arc_modified.m.' );

if is_lyap
    reference_name = 'LYAP_Xref_full_lev_10.mat';
else
    reference_name = sprintf( '%s_Xref_full_lev_10_lambda_10.mat', problem_type );
end
reference_file = fullfile( root, 'reference_solutions', reference_name );
if ~isfile( reference_file ) && strcmp( problem_type, 'NPDE' )
    legacy_file = fullfile( root, 'reference_solutions', 'NPDE_Wh_ref_lev_10.mat' );
    if isfile( legacy_file )
        reference_file = legacy_file;
    end
end
if ~isfile( reference_file )
    if is_lyap
        reference = Driver_ComputeLYAPFullReferenceDirect( 10 );
        reference_file = reference.file_path;
    else
        reference_file = computeNPDEFullReference( );
    end
end
ref = load( reference_file );
if isfield( ref, 'X_ref_full' )
    Xref = ref.X_ref_full;
    norm_ref = ref.norm_X_ref_full;
else
    Xref = ref.Wh_ref;
    norm_ref = ref.norm_Wh_ref;
end
assert( isequal( size( Xref ), [ 1025 1025 ] ) && all( isfinite( Xref( : ) ) ) && ...
    abs( norm( Xref, 'fro' )-norm_ref ) <= 1e-12*norm_ref, ...
    'RankStudy:Reference', 'Invalid %s reference.', problem_type );
if is_lyap
    assert( isfinite( ref.gradnorm_ref_full ) && ref.gradnorm_ref_full <= 1e-12, ...
        'RankStudy:Reference', 'Invalid LYAP reference gradient.' );
end
singular_values = svd( Xref, 'econ' );

pars_problem.problem_type = problem_type;
if ~is_lyap
    pars_problem.lambda = 10;
end
pars_problem.retr_type = 'ortho_ao';
pars_ML.sigma = 1/2;
pre.maxiter = 5;
pre.minstepsize = 1e-10;
pre.tolgradnorm = 1e-12;
pre.verbosity = 0;
post = pre;
if isfield( config, 'pre_smoothing_steps' )
    validateattributes( config.pre_smoothing_steps, {'numeric'}, {'scalar', 'integer', 'nonnegative'} );
    pre.maxiter = config.pre_smoothing_steps;
end
if isfield( config, 'post_smoothing_steps' )
    validateattributes( config.post_smoothing_steps, {'numeric'}, {'scalar', 'integer', 'nonnegative'} );
    post.maxiter = config.post_smoothing_steps;
end
coarse.maxiter = 1;
coarse.tolgradnorm = 1e-12;
coarse.verbosity = 0;
pars.maxiter = 0;
pars.tolgradnorm = tolgradnorm;
pars.verbosity = 0;
pars.kappa_H = 0.1;
pars.tol_coarse_gradient = 1e-16;
pars.gamma = 1;
pars.lambda_0 = 0.1;
pars.eta_1 = 1e-4;
pars.eta_2 = 0.9;
pars.gamma_1 = 0.5;
pars.gamma_3 = 3;
pars.lambda_min = 1e-18;
pars.reject_max = 50;
pars.max_reject_recursive = 20;
pars.lambda_parent_0 = 1.0;
pars.eta_2_parent = 0.8;

ranks = config.initial_rank:config.rank_increment:config.max_rank;
files = cell( 1, numel( ranks ) );
previous = [ ];
for j = 1:startStage-1
    files{j} = stageFile( root, problem_type, ranks( j ), config.study_tag );
    assert( isfile( files{j} ), 'RankStudy:Resume', ...
        'Missing saved stage K=%d.', ranks( j ) );
    data = load( files{j}, 'history' );
    previous = data.history;
    assert( previous.pars_problem.K==ranks( j ) && ...
        strcmp( normalizeProblemType( previous.pars_problem.problem_type ), problem_type ) && ...
        strcmp( previous.method, sprintf( 'RMAR1 %s rank study %s', problem_type, config.study_variant ) ) && ...
        ( previous.output.rank_plateau || previous.output.converged ) && ...
        strcmp( previous.rank_decision.action, 'increase' ) && ...
        previous.rank_decision.ambient_gradnorm > ...
            config.ambient_gradient_tolerance && ...
        isequal( previous.rank_control, config ), ...
        'RankStudy:Resume', 'Saved stage K=%d fails the current control.', ranks( j ) );
    if j > 1
        assert( strcmpi( previous.continuation.source_file, files{j-1} ), ...
            'RankStudy:Resume', 'Broken saved rank lineage at K=%d.', ranks( j ) );
    end
end
if startStage > 1
    reference_gradnorm = previous.reference_gradnorm;
end
for j = startStage:numel( ranks )
    K = ranks( j );
    pars_problem.K = K;
    pars.maxiter = config.max_cycles_per_rank;
    if j > 1
        pars.lambda_0 = 1e-2;
    end
    pars = rmar1CoarseStopDefaults( pars );
    pars.coarse_stop.mode = study.coarse_mode;
    pars.coarse_stop.coarsest_solver = study.coarsest_solver;
    if isfield( study, 'fixed_coarsest_iterations' )
        pars.coarse_stop.fixed_coarsest_iterations = study.fixed_coarsest_iterations;
    end
    if isfield( config, 'coarse_theta' )
        validateattributes( config.coarse_theta, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
        pars.coarse_stop.theta_H = config.coarse_theta;
    end
    rng( 1 );
    setup = prepareRMAR1RMGLSCase( pars_problem, pars_ML, pars, [ ] );
    if j == 1
        grad_ref = model.egrad( Xref, setup.hierarchy( end ).pars, ...
            setup.Gamma_h, setup.Precomputed );
        reference_gradnorm = norm( grad_ref, 'fro' );
        assert( reference_gradnorm <= 1e-12, 'RankStudy:Reference', ...
            'The full-space reference has an inaccurate gradient.' );
    end
    initialization_clock = tic;
    if j == 1
        initial_options = struct( 'maxiter', 100, 'tolgradnorm', 1e-8, 'verbosity', 0 );
        [ X0, initialization ] = rmar1CoarseInitialization( setup.hierarchy, K, initial_options, 1 );
        initialization.solver = 'ARC';
        initialization.source = which( 'rmar1CoarseInitialization' );
    else
        [ X0, initialization ] = rmar1NormalGradientEnrichment( ...
            setup.pb_F, previous.X_last, K, config.enrichment );
    end
    initialization.elapsed_study_seconds = toc( initialization_clock );
    assert( norm( X0.U'*X0.U-eye( K ), 'fro' ) < 1e-10 && ...
        norm( X0.V'*X0.V-eye( K ), 'fro' ) < 1e-10, ...
        'RankStudy:InitialPoint', 'Rank-lifted factors are not orthonormal.' );
    options.reference_full = Xref;
    options.stable_problem_type = problem_type;
    options.stable_Ah = setup.Precomputed( end ).Ah;
    options.stable_Ah_all = {setup.Precomputed.Ah};
    options.compute_reference_history = false;
    options.collect_work_diagnostics = false;
    options.record_after_corr = false;
    options.collect_progress = true;
    options.rank_control.enabled = true;
    options.rank_control.min_cycles = config.min_cycles_per_rank;
    options.rank_control.gradient_tolerance = config.gradient_tolerance;
    options.rank_control.step_fraction = config.step_fraction;
    options.rank_control.patience = config.patience;
    options.rank_control.ambient_gradient_tolerance = ...
        config.ambient_gradient_tolerance;
    if is_lyap
        options.rank_control.max_tangent_to_ambient_ratio = ...
            config.max_tangent_to_ambient_ratio;
    end
    options.rank_control.final_step_fraction = config.final_step_fraction;
    options.rank_control.final_patience = config.final_patience;
    options.rank_control.rank_strategy = config.rank_strategy;
    options.rank_control.relative_gradient_fraction = config.relative_gradient_fraction;
    options.rank_control.final_gradient_tolerance = config.final_gradient_tolerance;
    if isfield( config, 'final_coarse_precision_fallback' )
        validateattributes( config.final_coarse_precision_fallback, {'logical'}, {'scalar'} );
        options.rank_control.final_coarse_precision_fallback = config.final_coarse_precision_fallback;
    end
    options.rank_study = study;
    rng( 1 );
    [ Xlast, stat, outer, ~, output ] = runRMAR1ErrXStudyStableRecursiveWarmStart( ...
        X0, setup.hierarchy, pre, post, coarse, pars, options );
    floor_K = norm( singular_values( K+1:end ) )/norm_ref;
    assert( numel( outer.rel_err_full )==output.iter+1 && ...
        all( isfinite( outer.rel_err_full ) ) && ...
        all( outer.rel_err_full >= floor_K-1e-12 ), ...
        'RankStudy:History', 'Invalid error trajectory.' );
    ambient_gradient = setup.pb_F.egrad( Xlast );
    ambient_gradnorm = norm( ...
        ambient_gradient.U*ambient_gradient.S*ambient_gradient.V', 'fro' );
    if output.rank_plateau || output.converged
        if ambient_gradnorm <= config.ambient_gradient_tolerance
            rank_action = 'terminate';
        else
            rank_action = 'increase';
        end
    else
        rank_action = 'failed to reach rank plateau';
    end
    history.schema_version = 1;
    history.method = sprintf( 'RMAR1 %s rank study %s', problem_type, config.study_variant );
    history.rank_control = config;
    history.rank_decision.action = rank_action;
    history.rank_decision.ambient_gradnorm = ambient_gradnorm;
    history.rank_decision.ambient_tolerance = ...
        config.ambient_gradient_tolerance;
    history.rank_decision.tangent_gradnorm = output.gradnorm;
    history.rank_decision.reference_used_for_control = false;
    history.pars_problem = pars_problem;
    history.pars_ML = pars_ML;
    history.pars_RMAR1 = pars;
    history.pre = pre;
    history.post = post;
    history.coarse = coarse;
    history.initialization = initialization;
    history.recursive_regularization_state = stat.lambda_level;
    history.study = study;
    history.work_profile = stat.profile;
    if isfield( stat, 'forced_coarse_cycles' )
        history.forced_coarse_cycles = stat.forced_coarse_cycles;
    end
    history.timing = stat.timing;
    if isfield( stat, 'coarse_stop' )
        history.coarse_stop = stat.coarse_stop;
    end
    history.acceptance = struct( 'accepted', stat.accepted, 'pred', stat.pred, 'ared', stat.ared, 'fallback_reason', stat.fallback_reason );
    history.progress = stat.progress;
    history.phases = stat.phases;
    if isfield( stat, 'recursive_warm_start' )
        history.recursive_warm_start = stat.recursive_warm_start;
    end
    if j > 1
        history.continuation.from_rank = ranks( j-1 );
        history.continuation.source_file = files{j-1};
    else
        history.continuation.from_rank = 0;
        history.continuation.source_file = '';
    end
    history.outer = outer;
    history.output = output;
    history.rank_floor = floor_K;
    history.reference_file = reference_file;
    history.reference_gradnorm = reference_gradnorm;
    history.reference_norm = norm_ref;
    history.X_last = Xlast;
    history.precision_stops = [ stat.profile.precision_stops ];
    history.recursive_accepted = stat.profile( end ).recursive_accepted;
    history.recursive_attempts = sum( stat.step_type );
    history.solver_source = which( study.solver );
    history.solver_text = fileread( history.solver_source );
    for source_name = {'rmar1CoarseStopDefaults', 'rmar1AppendCoherentTerm', ...
            'rmar1RecursiveWarmStart', 'rmar1SeedRecursiveSolve', 'RMAR1_cycle_stableModelsWarmStart', ...
            'rmar1SolveCoarseWithStopWarmStart'}
        source = which( source_name{1} );
        history.recursive_model_sources.( source_name{1} ) = ...
            struct( 'path', source, 'text', fileread( source ) );
    end
    history.created = datestr( now, 'yyyy.mm.dd HH:MM:SS' );
    files{j} = stageFile( root, problem_type, K, config.study_tag );
    if isfile( files{j} )
        existing = load( files{j}, 'history' );
        existing_config = existing.history.rank_control;
        existing_config = setDefault( existing_config, 'rank_strategy', 'absolute' );
        existing_config = setDefault( existing_config, 'relative_gradient_fraction', 0.1 );
        existing_config = setDefault( existing_config, 'final_gradient_tolerance', existing_config.gradient_tolerance );
        assert( isequaln( existing_config, config ), 'RankStudy:Collision', ...
            'This result tag has different saved controls. Choose a unique study_tag.' );
    end
    saveRMLARMat( files{j}, struct( 'history', history ) );
    fprintf( [ 'K=%d: cycles=%d, err-X=%.8e, best-rank bound=%.8e, ' ...
        'ratio=%.3f, tangent grad=%.3e, ambient grad=%.3e, ' ...
        'stop=%s, decision=%s\nSaved: %s\n' ], ...
        K, output.iter, outer.rel_err_full( end ), floor_K, ...
        outer.rel_err_full( end )/floor_K, output.gradnorm, ambient_gradnorm, ...
        output.stop_reason, rank_action, files{j} );
    assert( ismember( rank_action, {'terminate', 'increase'} ), ...
        'RankStudy:Stage', 'Rank %d stopped with decision %s (%s).', K, rank_action, output.stop_reason );
    if strcmp( rank_action, 'terminate' )
        files = files( 1:j );
        fprintf( 'Automatic rank adaptivity complete at K=%d.\n', K );
        return
    end
    assert( j<numel( ranks ), 'RankStudy:RankCap', ...
        'Ambient gradient remains above tolerance at rank cap %d.', K );
    previous = history;
    clear history
end
end

function [ file ] = stageFile( root, problem_type, K, tag )
if strcmp( problem_type, 'LYAP' )
    name = sprintf( 'RMAR1_ErrX_LYAP_lev10_to4_K%d_autoRankStudy_%s.mat', K, tag );
else
    name = sprintf( 'RMAR1_ErrX_%s_lev10_to4_lambda10_K%d_autoRankStudy_%s.mat', problem_type, K, tag );
end
file = fullfile( root, 'results', name );
end

function [ config ] = setDefault( config, name, value )
if ~isfield( config, name ) || isempty( config.( name ) )
    config.( name ) = value;
end
end

function restoreSession( old_path, old_rng, old_dir, old_threads )
path( old_path );
rng( old_rng );
cd( old_dir );
maxNumCompThreads( old_threads );
end

function [ value ] = quadraticForm( D, diagonal_shift )
% Physical quadratic energy of an orthonormal zero-Dirichlet direction.
value = norm( diff( D.U, 1, 1 )*D.S, 'fro' )^2 + ...
    norm( diff( D.V, 1, 1 )*D.S', 'fro' )^2 + ...
    diagonal_shift*norm( D.S, 'fro' )^2;
end
