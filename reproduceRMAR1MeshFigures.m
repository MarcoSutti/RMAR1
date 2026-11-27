function [ files ] = reproduceRMAR1MeshFigures( )

% Reproduce Figures 5–12 on finest levels 10 through 14.
% Reuse matching per-level histories in results/mesh_studies when available.
root = fileparts( mfilename( 'fullpath' ) );
old_path = path;
old_rng = rng;
old_threads = maxNumCompThreads( 1 );
cleanup = onCleanup( @( ) restoreSession( old_path, old_rng, old_threads ) );
setupRMLARPath( root );

result_dir = fullfile( root, 'results', 'mesh_studies' );
plot_dir = fullfile( root, 'plots' );
if ~isfolder( result_dir )
    mkdir( result_dir );
end
if ~isfolder( plot_dir )
    mkdir( plot_dir );
end

levels = 10:14;
models = {'LYAP', 'NPDE'};
ranks = [ 2 6 ];
files = cell( 8, 1 );
for m = 1:numel( models )
    for r = 1:numel( ranks )
        problem = models{m};
        rank = ranks(r);
        histories = runMeshCase( problem, rank, levels, 1e-7, 100, result_dir );
        files{2*(m-1)+r} = plotStandard( histories, problem, rank, levels, plot_dir );
    end
end

target = 1e-14;
budgets = [ 100 25 ];
for r = 1:numel( ranks )
    histories = cell( 1, numel( models ) );
    min_grad = target;
    max_grad = target;
    for m = 1:numel( models )
        histories{m} = runMeshCase( models{m}, ranks(r), levels, target, budgets(r), result_dir );
        min_grad = min( [min_grad, cellfun( @( h ) min( h.outer.gradnorm ), histories{m} )] );
        max_grad = max( [max_grad, cellfun( @( h ) max( h.outer.gradnorm ), histories{m} )] );
    end
    y_limits = [10^( floor( log10( min_grad ) )-1 ), 10^ceil( log10( max_grad ) )];
    for m = 1:numel( models )
        files{4+2*(m-1)+r} = plotPrecision( ...
            histories{m}, models{m}, ranks(r), levels, target, y_limits, plot_dir );
    end
end
end

function [ histories ] = runMeshCase( problem, rank, levels, target, maxiter, result_dir )

pars_problem = struct( 'problem_type', problem, 'lambda', 10, 'retr_type', 'ortho_ao', 'K', rank );
pars_ML = struct( 'lev_finest', levels(1), 'lev_coarsest', 4, 'sigma', 1/2 );
pre = struct( 'maxiter', 2, 'minstepsize', 1e-10, 'tolgradnorm', 1e-12, 'verbosity', 0 );
post = pre;
post.maxiter = 10;
coarse = struct( 'maxiter', 1, 'tolgradnorm', 1e-12, 'verbosity', 0 );
pars = struct( 'maxiter', maxiter, 'tolgradnorm', target, 'verbosity', 0, ...
    'kappa_H', 0.1, 'tol_coarse_gradient', 0, 'gamma', 1, 'lambda_0', 1e-6, ...
    'eta_1', 0.25, 'eta_2', 0.70, 'gamma_1', 0.85, 'gamma_2', 0.30, 'gamma_3', 3, ...
    'lambda_min', 1e-10, 'reject_max', 50, 'max_reject_recursive', 20 );
pars.coarse_stop = struct( 'mode', 'accuracy', 'theta_H', 0.02, ...
    'max_inner_cycles', Inf, 'max_arc_iterations', Inf, 'max_rar1_iterations', Inf, ...
    'inner_maxtime', Inf, 'min_core_rcond', 0, 'chart_relative_radius', Inf, ...
    'coarsest_solver', 'RAR1', 'fixed_coarsest_iterations', 1, 'rar1_options', struct( ), ...
    'chart_failure_policy', 'reject', 'use_stable_models', true );
pars = rmar1CoarseStopDefaults( pars );
seed = 1;
init_options = struct( 'maxiter', 100, 'tolgradnorm', 1e-8, 'verbosity', 0 );
run_options.coarse_precision_fallback = target==1e-14;
histories = cell( size( levels ) );
for j = 1:numel( levels )
    pars_ML.lev_finest = levels(j);
    settings = struct( 'pars_problem', pars_problem, 'pars_ML', pars_ML, 'pars_RMAR1', pars, ...
        'pre', pre, 'post', post, 'coarse', coarse, 'seed', seed, ...
        'initialization_seed', seed, 'initialization_options', init_options, 'run_options', run_options );
    file = fullfile( result_dir, sprintf( 'RMAR1_MeshStudy_%s_lev%d_to_4_K%d_tol%.0e.mat', ...
        problem, levels(j), rank, target ) );
    if isfile( file )
        saved = load( file, 'history' );
        if isequaln( saved.history.settings, settings )
            histories{j} = saved.history;
            continue;
        end
    end
    rng( seed );
    setup = prepareRMAR1RMGLSCase( pars_problem, pars_ML, pars, [ ] );
    [ X0, initialization ] = prepareLYAPCoarseStartBenchmark( setup.hierarchy, rank, seed, init_options );
    rng( seed );
    [ ~, stat, outer, ~, output ] = runRMAR1CoarseStartBenchmark( ...
        X0, setup.hierarchy, pre, post, coarse, pars, run_options );
    assert( isequal( outer.iteration, 0:output.iter ) && ...
        numel( outer.gradnorm )==output.iter+1 && all( isfinite( outer.gradnorm ) & outer.gradnorm>0 ), ...
        'MeshStudy:History', 'Invalid outer history at finest level %d.', levels(j) );
    history = struct( 'settings', settings, 'initialization', initialization, ...
        'outer', outer, 'output', output, 'first_coarse_precision_fallback', [ ] );
    if run_options.coarse_precision_fallback
        history.first_coarse_precision_fallback = stat.coarse_precision_fallback_cycles( 1:min( 1, end ) );
    end
    saveRMLARMat( file, struct( 'history', history ) );
    histories{j} = history;
    fprintf( '%s rank %d, finest level %d, tolerance %.0e: %d cycles, gradient %.6e.\n', ...
        problem, rank, levels(j), target, output.iter, outer.gradnorm(end) );
end
end

function [ output_file ] = plotStandard( histories, problem, rank, levels, plot_dir )

[ fig, ax, colors, markers ] = meshAxes( );
cleanup = onCleanup( @( ) close( fig ) );
line_styles = {'-', '--', ':', '-.', '-'};
handles = gobjects( size( levels ) );
max_cycle = 0;
min_grad = 1;
max_grad = 1;
for j = 1:numel( levels )
    h = histories{j};
    grad = h.outer.gradnorm/h.outer.gradnorm(1);
    min_grad = min( min_grad, min( grad ) );
    max_grad = max( max_grad, max( grad ) );
    max_cycle = max( max_cycle, h.output.iter );
    label = sprintf( '$\\ell_{\\mathrm{f}} = %d$ (%d cycles)', levels(j), h.output.iter );
    if ~h.output.converged
        label = sprintf( '$\\ell_{\\mathrm{f}} = %d$ (%d cycles; $ > 10^{-7}$)', levels(j), h.output.iter );
    end
    handles(j) = plot( ax, h.outer.iteration, grad, 'Color', colors(j, :), ...
        'LineStyle', line_styles{j}, 'LineWidth', 1.5, 'Marker', markers{j}, ...
        'MarkerSize', 10, 'DisplayName', label );
end
set( ax, 'FontSize', 20 );
xlabel( ax, 'RMAR1 cycle $k$', 'Interpreter', 'latex', 'FontSize', 22 );
ylabel( ax, 'nR-grad', 'Interpreter', 'latex', 'FontSize', 22 );
xlim( ax, [0 max( 1, max_cycle )] );
y_bounds = [floor( log10( min_grad ) ), ceil( log10( max_grad ) )];
ylim( ax, 10.^[min( y_bounds(1), y_bounds(2)-1 ), y_bounds(2)] );
lgd = legend( ax, handles, 'Location', 'southwest', 'Interpreter', 'latex', 'FontSize', 14 );
lgd.Title.String = {sprintf( '%s, $r = %d$', getProblemPlotLabel( problem ), rank ), ...
    '$\theta^{\ell - 1} = 0.02$,\enspace{}$\kappa_{\ell - 1} = 0.1$', 'pre/post steps: 2/10'};
lgd.Title.Interpreter = 'latex';
lgd.Title.FontSize = 14;
output_file = fullfile( plot_dir, sprintf( ...
    'RMAR1_MeshStudy_%s_lev10_to_14_K%d_pre2_post10_coarseStart_gradient_RAR1_accuracy_theta_H_0.02_kappa_H_0.1.pdf', ...
    problem, rank ) );
exportMesh( fig, output_file );
end

function [ output_file ] = plotPrecision( histories, problem, rank, levels, target, y_limits, plot_dir )

[ fig, ax, colors, markers ] = meshAxes( );
cleanup = onCleanup( @( ) close( fig ) );
ax.Position = [ 0.17 0.125 0.79 0.835 ];
set( ax, 'FontSize', 18 );
yline( ax, target, ':', 'Color', [0.38 0.38 0.38], 'LineWidth', 1.15 );
handles = gobjects( size( levels ) );
for j = 1:numel( levels )
    h = histories{j};
    cycle = h.outer.iteration;
    grad = h.outer.gradnorm;
    % For a fallback in cycle k, plot the prefix through endpoint k-1.
    prefix_end = h.first_coarse_precision_fallback;
    if isempty( prefix_end )
        prefix_end = numel( cycle );
    end
    handles(j) = plot( ax, cycle(1:prefix_end), grad(1:prefix_end), ...
        'Color', colors(j, :), 'LineStyle', '-', 'LineWidth', 1.5, ...
        'Marker', markers{j}, 'MarkerSize', 7, ...
        'DisplayName', sprintf( '$\\ell_{\\mathrm{f}} = %d$', levels(j) ) );
    if prefix_end < numel( cycle )
        tail_count = numel( cycle )-prefix_end+1;
        interval = max( 1, ceil( (tail_count-1)/14 ) );
        plot( ax, cycle(prefix_end:end), grad(prefix_end:end), ...
            'Color', colors(j, :), 'LineStyle', '--', 'LineWidth', 1.5, ...
            'Marker', markers{j}, 'MarkerSize', 7, 'MarkerIndices', unique( [2:interval:tail_count, tail_count] ), ...
            'HandleVisibility', 'off' );
    end
end
xlim( ax, [0 25] );
ylim( ax, y_limits );
exponents = 2*ceil( log10( y_limits(1) )/2 ):2:floor( log10( y_limits(2) ) );
yticks( ax, 10.^exponents );
xlabel( ax, 'RMAR1 cycle $k$', 'Interpreter', 'latex', 'FontSize', 20 );
ylabel( ax, 'R-grad', 'FontSize', 18 );
lgd = legend( ax, handles, 'Location', 'northeast', ...
    'Interpreter', 'latex', 'FontSize', 14, 'AutoUpdate', 'off' );
lgd.Title.String = sprintf( '%s, $r = %d$', getProblemPlotLabel( problem ), rank );
lgd.Title.Interpreter = 'latex';
lgd.Title.FontSize = 14;
drawnow;
lgd.Units = 'normalized';
lgd.Position = lgd.Position + [-0.024 -0.018 0.024 0.018];
output_file = fullfile( plot_dir, sprintf( ...
    'RMAR1_MeshStudy_%s_lev10_to_14_K%d_tol1e-14_TaylorDiagnostic.pdf', getProblemPlotLabel( problem ), rank ) );
exportMesh( fig, output_file );
end

function [ fig, ax, colors, markers ] = meshAxes( )

fig = figure( 'Color', 'w', 'Visible', 'off', 'Units', 'points', 'Position', [80 80 492 560] );
ax = axes( 'Parent', fig );
hold( ax, 'on' );
grid( ax, 'on' );
box( ax, 'on' );
ax.Toolbar.Visible = 'off';
set( ax, 'YScale', 'log', 'TickLabelInterpreter', 'latex' );
options_plot;
colors = [Cerulean; Cherry; Moss; Purple; Merigold];
markers = {'o', 's', '^', 'd', 'v'};
end

function exportMesh( fig, file )

exportgraphics( fig, file, 'ContentType', 'vector', 'Units', 'points', ...
    'Width', 492, 'Height', 560, 'PreserveAspectRatio', 'off', 'Padding', 'figure' );
fprintf( 'Saved %s\n', file );
end

function restoreSession( old_path, old_rng, old_threads )

path( old_path );
rng( old_rng );
maxNumCompThreads( old_threads );
end
