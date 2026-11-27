function [ output ] = runRMAR1RuntimeTable( root, options )

% function [ output ] = runRMAR1RuntimeTable( root, options )
% Purpose: Runs fresh paired RMAR1/RMGLS benchmarks and exports the
%          LYAP, NPDE and SACE manuscript-style runtime tables.
% Created: 2026.11.27
%
% options.problem_types selects a subset of {'LYAP', 'NPDE', 'SACE'}.
% Other option fields can override the numerical and output settings below.
% Run with profiling off. Setup and initialization are outside the timers.

if nargin < 1 || isempty( root )
    root = fileparts( fileparts( mfilename( 'fullpath' ) ) );
end
if nargin < 2
    options = struct( );
end
validateattributes( options, {'struct'}, {'scalar'} );
old_path = path;
path_guard = onCleanup( @( ) path( old_path ) );
setupRMLARPath( root );
[ ok, root_attributes ] = fileattrib( root );
assert( ok && root_attributes.directory, 'Runtime:Root', 'Cannot access the release folder.' );
root = root_attributes.Name;

settings = struct( 'finest_level', 10:16, 'coarsest_level', 4, 'rank', 5, ...
    'lambda', 10, 'epsilon', 0.02, 'sace_forcing', 'zero', ...
    'pre_steps', 2, 'post_steps', 10, 'lambda_0', 1e-6, 'lambda_min', 1e-10, ...
    'theta_H', 0.02, 'tolgradnorm', 1e-7, 'max_outer_iterations', 100, 'num_runs', 6, ...
    'warmups_per_method', 2, 'num_threads', 1, 'seed', 1, 'initialization_seed', 1, ...
    'result_directory', fullfile( root, 'results' ), 'table_directory', fullfile( root, 'tables' ) );
problem_types = {'LYAP', 'NPDE', 'SACE'};
if isfield( options, 'problem_types' )
    problem_types = cellfun( @normalizeProblemType, cellstr( options.problem_types ), 'UniformOutput', false );
    options = rmfield( options, 'problem_types' );
end
assert( ~isempty( problem_types ) && numel( unique( problem_types ) )==numel( problem_types ) && ...
    all( ismember( problem_types, {'LYAP', 'NPDE', 'SACE'} ) ), ...
    'Runtime:ProblemTypes', 'Choose distinct problems from LYAP, NPDE and SACE.' );
option_fields = fieldnames( options );
assert( all( ismember( option_fields, fieldnames( settings ) ) ), 'Runtime:Option', 'Unknown runtime setting.' );
for j = 1:numel( option_fields )
    name = option_fields{j};
    settings.( name ) = options.( name );
end
if ~isfolder( settings.table_directory ), mkdir( settings.table_directory ); end
[ ok, table_attributes ] = fileattrib( settings.table_directory );
assert( ok && table_attributes.directory, 'Runtime:Output', 'Cannot access the table directory.' );
table_file = fullfile( table_attributes.Name, 'RMAR1_runtime_tables.tex' );
temporary_table = [ tempname( table_attributes.Name ) '.tex' ];
table_guard = onCleanup( @( ) removeTemporaryTable( temporary_table ) );

results = cell( size( problem_types ) );
for j = 1:numel( problem_types )
    model_settings = settings;
    model_settings.problem_type = problem_types{j};
    if strcmp( model_settings.problem_type, 'SACE' )
        if ~isfield( options, 'finest_level' ), model_settings.finest_level = 10:13; end
        if ~isfield( options, 'post_steps' ), model_settings.post_steps = 5; end
        if ~isfield( options, 'theta_H' ), model_settings.theta_H = 0.001; end
    end
    results{j} = runRuntimeExperiment( model_settings );
    writeRuntimeManuscriptTable( temporary_table, results{j} );
end
[ ok, message ] = movefile( temporary_table, table_file, 'f' );
assert( ok, 'Runtime:Output', 'Cannot save %s: %s', table_file, message );
output = struct( 'table_file', table_file, 'benchmarks', [ results{:} ] );
fprintf( 'Manuscript runtime tables: %s\n', table_file );
end

function removeTemporaryTable( filename )

if isfile( filename ), delete( filename ); end
end

function result = runRuntimeExperiment( settings )

validateattributes( settings.num_runs, {'numeric'}, {'scalar', 'integer', 'positive', 'finite'} );
validateattributes( settings.warmups_per_method, {'numeric'}, {'scalar', 'integer', 'nonnegative', 'finite'} );
validateattributes( settings.coarsest_level, {'numeric'}, {'scalar', 'integer', 'positive', 'finite'} );
validateattributes( settings.finest_level, {'numeric'}, {'vector', 'nonempty', 'integer', 'finite', '>', settings.coarsest_level} );
levels = settings.finest_level( : );
assert( numel( unique( levels ) )==numel( levels ), 'Runtime:Levels', 'Finest levels must be distinct.' );
validateattributes( settings.rank, {'numeric'}, {'scalar', 'integer', 'positive', '<=', 2^settings.coarsest_level-1} );
validateattributes( settings.pre_steps, {'numeric'}, {'scalar', 'integer', 'nonnegative', 'finite'} );
validateattributes( settings.post_steps, {'numeric'}, {'scalar', 'integer', 'nonnegative', 'finite'} );
validateattributes( settings.num_threads, {'numeric'}, {'scalar', 'integer', 'positive', 'finite'} );
validateattributes( settings.lambda, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( settings.lambda_0, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( settings.lambda_min, {'numeric'}, {'scalar', 'real', 'finite', 'positive', '<=', settings.lambda_0} );
validateattributes( settings.theta_H, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( settings.tolgradnorm, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( settings.max_outer_iterations, {'numeric'}, {'scalar', 'integer', 'positive', 'finite'} );
profile_status = profile( 'status' );
assert( strcmp( profile_status.ProfilerStatus, 'off' ), ...
    'Runtime:Profiler', 'Turn profiling off before wall-time benchmarking: profile off.' );
old_rng = rng;
old_threads = maxNumCompThreads( settings.num_threads );
guard = onCleanup( @( ) restoreRuntimeSession( old_rng, old_threads ) );
if ~isfolder( settings.result_directory ), mkdir( settings.result_directory ); end
[ ok, output_directory ] = fileattrib( settings.result_directory );
assert( ok && output_directory.directory, 'Runtime:Output', 'Cannot access the results directory.' );
settings.result_directory = output_directory.Name;
output_prefix = '';
if strcmp( settings.problem_type, 'SACE' )
    validateattributes( settings.epsilon, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
    settings.sace_forcing = validatestring( settings.sace_forcing, {'zero', 'NPDE'} );
    output_prefix = 'SACE_';
end
directory = fullfile( settings.result_directory, ...
    [ 'Runtime_RMAR1_RMGLS_' settings.problem_type '_' ...
      char( datetime( 'now', 'Format', 'yyyyMMdd_HHmmss_SSS' ) ) ] );
[ created, message, message_id ] = mkdir( directory );
assert( created && isempty( message_id ), 'Runtime:Output', 'Cannot create a new results folder at %s: %s', directory, message );
fprintf( 'Results: %s\n', directory );

median_seconds = NaN( numel( levels ), 2 );
median_cycles = NaN( numel( levels ), 2 );
maximum_gradient = NaN( numel( levels ), 2 );
runs_by_level = cell( numel( levels ), 1 );
for j = 1:numel( levels )
    level_settings = settings;
    level_settings.finest_level = levels( j );
    level_settings.result_directory = '..'; % The parent of the run folder.
    level_name = sprintf( 'level_%d', levels( j ) );
    mkdir( fullfile( directory, level_name ) );
    level_result = runRuntimeLevel( level_settings, directory, level_name, output_prefix );
    median_seconds( j, : ) = level_result.summary.median_seconds.';
    median_cycles( j, : ) = level_result.summary.median_outer_cycles.';
    maximum_gradient( j, : ) = level_result.summary.maximum_gradient.';
    runs_by_level{j} = addvars( level_result.runs, repmat( levels( j ), height( level_result.runs ), 1 ), ...
        'Before', 'method', 'NewVariableNames', 'finest_level' );
end

speedup = median_seconds( :, 2 )./median_seconds( :, 1 );
summary = table( levels, median_seconds( :, 1 ), median_seconds( :, 2 ), speedup, ...
    median_cycles( :, 1 ), median_cycles( :, 2 ), maximum_gradient( :, 1 ), maximum_gradient( :, 2 ), ...
    'VariableNames', {'Level', 'RMAR1_s', 'RMGLS_s', 'Speedup', 'RMAR1_cycles', 'RMGLS_cycles', ...
    'RMAR1_gradnorm', 'RMGLS_gradnorm'} );
runs = vertcat( runs_by_level{:} );
result = struct( 'directory', directory, 'settings', settings, 'summary', summary, ...
    'runs', runs, 'output_prefix', output_prefix, 'complete', true );
end

function result = runRuntimeLevel( settings, run_folder, level_name, output_prefix )

directory = fullfile( run_folder, level_name );
configs = runtimeConfigurations( settings );
names = {'RMAR1', 'RMGLS'};
fprintf( 'Fresh %s / %s comparison for %s: level %d, rank %d, smoothing %d/%d, %d thread(s).\n', ...
    names{1}, names{2}, settings.problem_type, settings.finest_level, settings.rank, ...
    settings.pre_steps, settings.post_steps, settings.num_threads );
fprintf( 'Physical gradient target %g; %d excluded warmups and %d measured runs per method.\n', ...
    settings.tolgradnorm, settings.warmups_per_method, settings.num_runs );
fprintf( 'Results: %s\n', directory );

setup_clock = tic;
rng( settings.seed );
c = configs{1};
setup = prepareRMAR1RMGLSCase( c.pars_problem, c.pars_ML, c.pars_RMAR1, [ ] );
[ X0, initialization ] = rmar1CoarseInitialization( setup.hierarchy, settings.rank, ...
    c.initialization_options, settings.initialization_seed );
setup_seconds = toc( setup_clock );
clear setup
save( fullfile( directory, [ output_prefix 'inputs.mat' ] ), 'configs', 'X0', 'initialization', 'settings', '-v7.3' );

result = struct( 'directory', level_name, 'settings', settings, 'configurations', {configs}, ...
    'initialization', initialization, 'initial_point', X0, 'setup_seconds', setup_seconds, ...
    'matlab_version', version, 'computer', computer, ...
    'rmar1_runner', 'runRMAR1CoarseStartBenchmark', ...
    'rmgls_runner', 'runRMGLSCoarseStartBenchmark', 'complete', false );
warmups = struct( [ ] );
runs = struct( [ ] );
for repetition = 1:settings.warmups_per_method
    for algorithm = 1:2
        raw_file = sprintf( '%s/%swarmup_%02d_%s.mat', level_name, output_prefix, repetition, names{algorithm} );
        row = runtimeCase( configs{algorithm}, X0, run_folder, raw_file, names{algorithm}, 'warmup', repetition, algorithm );
        if isempty( warmups ), warmups = row; else, warmups( end+1 ) = row; end
        writetable( struct2table( warmups ), fullfile( directory, [ output_prefix 'warmups.csv' ] ) );
    end
end
for repetition = 1:settings.num_runs
    order = [ 1 2 ];
    if mod( repetition, 2 )==0, order = [ 2 1 ]; end
    for position = 1:2
        algorithm = order( position );
        raw_file = sprintf( '%s/%srun_%02d_%s.mat', level_name, output_prefix, repetition, names{algorithm} );
        row = runtimeCase( configs{algorithm}, X0, run_folder, raw_file, names{algorithm}, 'measured', repetition, position );
        if isempty( runs ), runs = row; else, runs( end+1 ) = row; end
        writetable( struct2table( runs ), fullfile( directory, [ output_prefix 'runs.csv' ] ) );
    end
end

result.runs = struct2table( runs );
result.warmups = table( );
if ~isempty( warmups ), result.warmups = struct2table( warmups ); end
median_seconds = NaN( 2, 1 );
minimum_seconds = NaN( 2, 1 );
maximum_seconds = NaN( 2, 1 );
median_outer_cycles = NaN( 2, 1 );
converged_runs = zeros( 2, 1 );
pause_flags = zeros( 2, 1 );
maximum_gradient = NaN( 2, 1 );
for algorithm = 1:2
    selected = runs( strcmp( {runs.method}, names{algorithm} ) );
    converged_runs( algorithm ) = nnz( [ selected.converged ] );
    pause_flags( algorithm ) = nnz( [ selected.suspect_pause ] );
    maximum_gradient( algorithm ) = max( [ selected.gradient ] );
    if all( [ selected.converged ] ) && ~any( [ selected.suspect_pause ] )
        median_seconds( algorithm ) = median( [ selected.seconds ] );
        minimum_seconds( algorithm ) = min( [ selected.seconds ] );
        maximum_seconds( algorithm ) = max( [ selected.seconds ] );
        median_outer_cycles( algorithm ) = median( [ selected.cycles ] );
    end
end
method = string( names ).';
measured_runs = repmat( settings.num_runs, 2, 1 );
result.summary = table( method, measured_runs, converged_runs, pause_flags, median_seconds, ...
    minimum_seconds, maximum_seconds, maximum_gradient, median_outer_cycles );
result.speedup = median_seconds( 2 )/median_seconds( 1 );
result.complete = true;
writetable( result.summary, fullfile( directory, [ output_prefix 'summary.csv' ] ) );
save( fullfile( directory, [ output_prefix 'benchmark.mat' ] ), 'result', '-v7.3' );
if ~isfinite( result.speedup )
    fprintf( 'Time-to-target comparison unavailable at level %d. Inspect convergence and pause flags in %sruns.csv.\n', ...
        settings.finest_level, output_prefix );
end
fprintf( 'Saved fresh results in %s\n', directory );
end

function writeRuntimeManuscriptTable( filename, result )

summary = result.summary;
runs = result.runs;
settings = result.settings;
[ ~, run_folder ] = fileparts( result.directory );
names = {'RMAR1', 'RMGLS'};
headings = {'\algname{}', 'RMGLS'};
median_seconds = summary{:, {'RMAR1_s', 'RMGLS_s'}};
mean_seconds = NaN( size( median_seconds ) );
last_gradient = NaN( size( median_seconds ) );
entries = cell( height( summary ), 1 );
for j = 1:height( summary )
    digits = sprintf( '%.0f', ( 2^double( summary.Level( j ) )+1 )^2 );
    for position = numel( digits )-2:-3:2
        digits = [ digits( 1:position-1 ) '\,' digits( position:end ) ];
    end
    entries{j} = digits;
    for algorithm = 1:2
        selected = runs( runs.finest_level==summary.Level( j ) & strcmp( runs.method, names{algorithm} ), : );
        [ ~, last ] = max( selected.repetition );
        last_gradient( j, algorithm ) = selected.gradient( last );
        if isfinite( median_seconds( j, algorithm ) )
            mean_seconds( j, algorithm ) = mean( selected.seconds );
        end
    end
end

parts = strsplit( sprintf( '%.15g', settings.tolgradnorm ), 'e' );
tolerance = parts{1};
if numel( parts )==2
    power = sprintf( '10^{%d}', str2double( parts{2} ) );
    if strcmp( tolerance, '1' ), tolerance = power; else, tolerance = [ tolerance ' \times ' power ]; end
end
caption = sprintf( ['Comparison of \\algname{} and RMGLS for the %s. Solver times are in seconds and report ' ...
    'the mean and median over %d measured runs per method and level. Timing excludes %d warmups per method and level, ' ...
    'problem setup, and coarse-grid initialization. The computational thread limit is %d. Both methods use rank $r = %d$, ' ...
    'presmoothing and postsmoothing budgets of %d and %d steps, the same coarse-grid starting point at each level, ' ...
    'and an absolute Riemannian gradient tolerance of $%s$. The gradient norm is from the last measured run for each method and level.'], ...
    runtimeLatexProblem( settings ), settings.num_runs, settings.warmups_per_method, settings.num_threads, settings.rank, ...
    settings.pre_steps, settings.post_steps, tolerance );
if all( runs.converged )
    caption = [ caption ' All measured runs reached the tolerance.' ];
else
    caption = [ caption sprintf( ' %d of %d measured runs reached the tolerance.', nnz( runs.converged ), height( runs ) ) ];
end
caption = [ caption ' Bold marks the lower time for each statistic at a given level.' ];
if any( ~isfinite( [ median_seconds last_gradient ] ), 'all' )
    caption = [ caption ' A dash marks an unavailable value. A timing summary requires every measured run for that method and level to reach the tolerance without a flagged pause.' ];
end

[ fid, message ] = fopen( filename, 'a', 'n', 'UTF-8' );
assert( fid~=-1, 'Runtime:LatexFile', 'Cannot write %s: %s', filename, message );
guard = onCleanup( @( ) fclose( fid ) );
separator = '%=====================================================';
fprintf( fid, '%s\n', separator, [ '% TABLE: Comparisons of RMAR1 and RMGLS for ' settings.problem_type ], ...
    '% Requires amsmath and booktabs.', [ '% Source: ' run_folder '/level_*/' result.output_prefix 'runs.csv.' ], separator, ...
    '\begin{table}[htbp]', '    \providecommand{\algname}{RMAR1}', [ '    \caption{' caption '}' ], ...
    [ '    \label{tab:comparison_' settings.problem_type '}' ], '    \begin{center}', ...
    '        \begin{tabular}{crccc}', '            \toprule', ...
    ['            $ \ell_{\mathrm{f}} $ & $ (2^{\ell_{\mathrm{f}}} + 1)^{2} $ & ' ...
    '\begin{tabular}[c]{@{}c@{}}time\\(avg.)\end{tabular} & \begin{tabular}[c]{@{}c@{}}time\\(median)\end{tabular} & ' ...
    '$ \| \operatorname{grad} f^{\ell_{\mathrm{f}}}( X^{(\mathrm{end})} ) \|_{\mathrm{F}} $ \\'] );
for algorithm = 1:2
    other = 3-algorithm;
    heading = sprintf( '            \\multicolumn{5}{c}{%s -- rank %d} \\\\', headings{algorithm}, settings.rank );
    fprintf( fid, '%s\n', '            \midrule \midrule', heading, '            \midrule' );
    for j = 1:height( summary )
        average = manuscriptTimingCell( mean_seconds( j, algorithm ), mean_seconds( j, other ) );
        median_value = manuscriptTimingCell( median_seconds( j, algorithm ), median_seconds( j, other ) );
        fprintf( fid, '            %d & %16s & %15s & %15s & %s %s\n', summary.Level( j ), entries{j}, ...
            average, median_value, runtimeLatexGradient( last_gradient( j, algorithm ) ), '\\' );
    end
end
fprintf( fid, '%s\n', '            \bottomrule', '        \end{tabular}', '    \end{center}', '\end{table}', '', separator );
end

function description = runtimeLatexProblem( settings )

description = [ settings.problem_type ' problem' ];
if strcmp( settings.problem_type, 'SACE' )
    description = [ description sprintf( ' ($\\varepsilon = %g$, %s forcing)', settings.epsilon, settings.sace_forcing ) ];
elseif ~strcmp( settings.problem_type, 'LYAP' )
    description = [ description sprintf( ' ($\\lambda = %g$)', settings.lambda ) ];
end
end

function cell_text = runtimeLatexGradient( value )

cell_text = '--';
if isfinite( value )
    parts = strsplit( sprintf( '%.3e', value ), 'e' );
    cell_text = sprintf( '$%s \\times 10^{%d}$', parts{1}, str2double( parts{2} ) );
end
end

function cell_text = manuscriptTimingCell( value, other_value )

cell_text = '--';
if isfinite( value )
    cell_text = sprintf( '%.2f', value );
    if isfinite( other_value ) && value<other_value
        cell_text = [ '\textbf{' cell_text '}' ];
    end
end
end

function configs = runtimeConfigurations( settings )

c.pars_problem = struct( 'problem_type', settings.problem_type, 'lambda', settings.lambda, ...
    'retr_type', 'ortho_ao', 'K', settings.rank );
if strcmp( settings.problem_type, 'SACE' )
    c.pars_problem.epsilon = settings.epsilon;
    c.pars_problem.sace_forcing = settings.sace_forcing;
end
c.pars_ML = struct( 'lev_finest', settings.finest_level, 'lev_coarsest', settings.coarsest_level, 'sigma', 1/2 );
c.seed = settings.seed;
c.initialization_seed = settings.initialization_seed;
c.initialization_options = struct( 'maxiter', 100, 'tolgradnorm', 1e-8, 'verbosity', 0 );
c.pre = struct( 'maxiter', settings.pre_steps, 'minstepsize', 1e-10, 'tolgradnorm', 1e-12, 'verbosity', 0 );
c.post = c.pre;
c.post.maxiter = settings.post_steps;
c.coarse = struct( 'maxiter', 1, 'tolgradnorm', 1e-12, 'verbosity', 0 );
c.pars_RMAR1 = struct( 'maxiter', settings.max_outer_iterations, 'tolgradnorm', settings.tolgradnorm, ...
    'verbosity', 0, 'kappa_H', 0.1, 'tol_coarse_gradient', 0, 'gamma', 1, ...
    'lambda_0', settings.lambda_0, 'eta_1', 0.25, 'eta_2', 0.70, 'gamma_1', 0.85, ...
    'gamma_2', 0.30, 'gamma_3', 3, 'lambda_min', settings.lambda_min, ...
    'reject_max', 50, 'max_reject_recursive', 20 );
c.pars_RMAR1.coarse_stop = struct( 'mode', 'accuracy', 'theta_H', settings.theta_H, ...
    'max_inner_cycles', Inf, 'max_arc_iterations', Inf, 'max_rar1_iterations', Inf, ...
    'inner_maxtime', Inf, 'min_core_rcond', 0, 'chart_relative_radius', Inf, ...
    'coarsest_solver', 'RAR1', 'fixed_coarsest_iterations', 1, 'rar1_options', struct( ), ...
    'chart_failure_policy', 'reject', 'use_stable_models', true );
configs = {c, c};
c.pars_RMAR1.lambda_0 = 1e-4; % Retain the recorded benchmark setup for RMGLS.
c.pars_RMAR1.lambda_min = 1e-6;
c.coarse = struct( 'maxiter', 40, 'minstepsize', 1e-12, 'tolgradnorm', 1e-12, 'verbosity', 0 );
c.pars_RMGLS = struct( 'problem_type', c.pars_problem.problem_type, 'lambda', c.pars_problem.lambda, ...
    'lev_finest', settings.finest_level, 'lev_coarsest', settings.coarsest_level, 'gamma', 1, ...
    'mgiter', settings.max_outer_iterations, 'sigma', 1/2, 'verbosity', 0, 'eps_cvg', settings.tolgradnorm, ...
    'retr_type', 'ortho_ao', 'K', settings.rank );
if strcmp( settings.problem_type, 'SACE' )
    c.pars_RMGLS.epsilon = c.pars_problem.epsilon;
end
c.options_ls = struct( 'ls_initial_stepsize', 20, 'ls_suff_decr', 0.15, 'verbosity', 0 );
configs{2} = c;
end

function row = runtimeCase( c, X0, run_folder, raw_file, method, phase, repetition, position )

filename = fullfile( run_folder, raw_file );
fprintf( '%s %d: %s, shared initial point.\n', phase, repetition, method );
rng( c.seed );
setup = prepareRMAR1RMGLSCase( c.pars_problem, c.pars_ML, c.pars_RMAR1, [ ] );
rng( c.seed );
options = struct( 'compute_reference_history', false, 'collect_work_diagnostics', false, ...
    'record_smoothing_trace', false, 'record_singular_values', false );
diagnostics = [ ];
cpu_clock = cputime;
wall_clock = tic;
try
    if strcmp( method, 'RMAR1' )
        [ X, stat, outer, diagnostics, output ] = runRMAR1CoarseStartBenchmark( ...
            X0, setup.hierarchy, c.pre, c.post, c.coarse, c.pars_RMAR1, options );
    else
        [ X, stat, outer, output ] = runRMGLSCoarseStartBenchmark( X0, setup.pb_F, ...
            c.pars_RMGLS, c.pre, c.post, c.coarse, c.options_ls, setup.Gamma_h, setup.Precomputed );
    end
    seconds = toc( wall_clock );
    cpu_seconds = cputime-cpu_clock;
catch exception
    seconds = toc( wall_clock );
    failure = struct( 'method', method, 'phase', phase, 'seconds', seconds, ...
        'error_identifier', exception.identifier, 'error_report', getReport( exception, 'extended', 'hyperlinks', 'off' ) );
    save( filename, 'failure', 'c', 'X0', '-v7.3' );
    rethrow( exception );
end
gradient = runtimePhysicalGradient( X, setup, c.pars_problem.problem_type );
assert( abs( gradient-output.gradnorm )<1e-11, 'Independent physical gradient check failed.' );
assert( abs( setup.pb_F.cost( X )-output.cost )<1e-12, 'Physical objective check failed.' );
converged = gradient<=c.pars_RMAR1.tolgradnorm;
if strcmp( method, 'RMAR1' ), assert( output.converged==converged ); end
rank_value = c.pars_problem.K;
assert( norm( X.U'*X.U-eye( rank_value ), 'fro' )<1e-10 && ...
    norm( X.V'*X.V-eye( rank_value ), 'fro' )<1e-10, 'Nonorthogonal final factors.' );
singular_values = svd( X.S );
assert( min( singular_values )>100*eps( max( singular_values ) ), 'Numerical rank loss.' );
certificates = NaN;
if strcmp( method, 'RMAR1' )
    certificates = 0;
    if isfield( stat, 'coarse_stop' ) && ~isempty( stat.coarse_stop.records )
        records = stat.coarse_stop.records;
        assert( all( [ records.returned_candidate ] ) && all( [ records.criterion_met ] ) );
        assert( all( [ records.model_decrease ]>0 ) && all( [ records.numerical_valid ] ) );
        assert( all( [ records.riemannian_gradnorm ]<=[ records.threshold ] ) );
        assert( all( [ records.theta_H ]==c.pars_RMAR1.coarse_stop.theta_H ) );
        certificates = numel( records );
    end
end
if isfield( stat, 'coarse_stop' ), stat.coarse_stop.trace = {}; end
row = struct( 'method', method, 'phase', phase, 'repetition', repetition, 'position', position, ...
    'seconds', seconds, 'cpu_seconds', cpu_seconds, 'gradient', gradient, 'final_cost', output.cost, ...
    'cycles', output.iter, 'converged', converged, ...
    'suspect_pause', seconds>max( 10, 6*max( cpu_seconds, 0.001 ) ), ...
    'verified_coarse_certificates', certificates, 'raw_file', raw_file );
entry = struct( 'summary', row, 'X', X, 'outer', outer, 'output', output, 'stat', stat, 'diagnostics', diagnostics );
save( filename, 'entry', 'c', 'X0', '-v7.3' );
fprintf( '  %.3f s; %d cycles; physical gradient %.3e; target reached %d.\n', ...
    seconds, output.iter, gradient, converged );
end

function value = runtimePhysicalGradient( X, setup, problem_type )

if strcmp( problem_type, 'LYAP' )
    Ah = setup.Precomputed( end ).Ah;
    forcing = setup.Gamma_h( end );
    h = 1/( size( X.U, 1 )-1 );
    AU = Ah*X.U;
    AV = Ah'*X.V;
    EV = AU*( X.S*( X.V'*X.V ) )+X.U*( X.S*( AV'*X.V ) )-h^2*forcing.U*( forcing.S*( forcing.V'*X.V ) );
    ETU = X.V*( X.S'*( AU'*X.U ) )+AV*( X.S'*( X.U'*X.U ) )-h^2*forcing.V*( forcing.S'*( forcing.U'*X.U ) );
    EV( [ 1 end ], : ) = 0;
    ETU( [ 1 end ], : ) = 0;
else
    % Project the model's Euclidean gradient in factored form.
    E = setup.pb_F.egrad( X );
    EV = E.U*( E.S*( E.V'*X.V ) );
    ETU = E.V*( E.S'*( E.U'*X.U ) );
end
C = X.U'*EV;
value = sqrt( norm( C, 'fro' )^2+norm( EV-X.U*C, 'fro' )^2+norm( ETU-X.V*C', 'fro' )^2 );
end

function restoreRuntimeSession( old_rng, old_threads )

rng( old_rng );
maxNumCompThreads( old_threads );
end
