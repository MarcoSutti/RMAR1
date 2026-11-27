function [ output_file ] = Driver_Plot_RMAR1_AutoRankStudy( problem_type, study_tag, fixed_rank_file, horizontal_axis, allow_rank_cap, show_rank_bounds )

% function [ output_file ] = Driver_Plot_RMAR1_AutoRankStudy( problem_type, study_tag, fixed_rank_file, horizontal_axis, allow_rank_cap, show_rank_bounds )
% Purpose: Plots the error history of a saved rank-adaptivity study.
%          The saved controls determine the initial rank and rank increment.
% Created:     2026.11.21
% Last change: 2026.11.21
%
% Replot the manuscript LYAP or NPDE study after running the 'rank' workflow.
% Driver_Plot_RMAR1_AutoRankStudy('LYAP','arcConvergenceStartRank1Ambient1e10',[],'cycles',false,false)
% Driver_Plot_RMAR1_AutoRankStudy('NPDE','arcCoarseStartRank1Ambient1e10RankCap20',[],'cycles',false,false)
% Reads saved histories only; no optimization is performed.
% An optional fixed-rank MAT history is plotted on the same axis.
% Use 'time' instead of the default 'cycles' to include coarse setup and rank enrichment.
% Set allow_rank_cap to true to include a complete run stopped at the rank cap.
% Set show_rank_bounds to false to omit the best-rank lines and their labels.

root = fileparts( mfilename( 'fullpath' ) );
addpath( fullfile( root, 'utils_RMLAR' ) );
if nargin < 1 || isempty( problem_type )
    problem_type = 'LYAP';
end
if nargin < 2 || isempty( study_tag )
    study_tag = 'warmFixedARC';
end
if nargin < 4 || isempty( horizontal_axis )
    horizontal_axis = 'cycles';
end
if nargin < 5 || isempty( allow_rank_cap )
    allow_rank_cap = false;
end
assert( islogical( allow_rank_cap ) && isscalar( allow_rank_cap ), ...
    'RankStudyPlot:AllowRankCap', 'Use a scalar logical value for allow_rank_cap.' );
assert( ( ( ischar( horizontal_axis ) && isrow( horizontal_axis ) ) || ...
    ( isstring( horizontal_axis ) && isscalar( horizontal_axis ) ) ) && ...
    any( strcmp( horizontal_axis, {'cycles', 'time'} ) ), ...
    'RankStudyPlot:Axis', 'Choose ''cycles'' or ''time'' for the horizontal axis.' );
if nargin < 6 || isempty( show_rank_bounds )
    show_rank_bounds = true;
end
validateattributes( show_rank_bounds, {'logical'}, {'scalar'} );
plot_time = strcmp( horizontal_axis, 'time' );
assert( ischar( study_tag ) && isrow( study_tag ) && ...
    ~isempty( regexp( study_tag, '^[A-Za-z][A-Za-z0-9_]*$', 'once' ) ), ...
    'RankStudyPlot:Tag', 'Use a simple alphanumeric study tag.' );
problem_type = normalizeProblemType( problem_type );
is_lyap = strcmp( problem_type, 'LYAP' );
prefix = 'RMAR1_ErrX_LYAP_lev10_to4_';
if ~is_lyap
    prefix = sprintf( 'RMAR1_ErrX_%s_lev10_to4_lambda10_', problem_type );
end
result_dir = fullfile( root, 'results' );
listing = dir( fullfile( result_dir, [ prefix, 'K*_autoRankStudy_', study_tag, '.mat' ] ) );
assert( ~isempty( listing ), 'RankStudyPlot:Missing', 'No saved histories found for study %s.', study_tag );
saved_ranks = arrayfun( @( z ) str2double( regexp( z.name, '_K(\d+)_autoRankStudy_', 'tokens', 'once' ) ), listing );
assert( all( isfinite( saved_ranks ) ), 'RankStudyPlot:Filename', 'A saved study filename has an invalid rank.' );
[ ~, first ] = min( saved_ranks );
data = load( fullfile( listing( first ).folder, listing( first ).name ), 'history' );
first_stage = data.history;
control = first_stage.rank_control;
assert( isfield( control, 'initial_rank' ) && isfield( control, 'rank_increment' ) && ...
    isfield( control, 'max_rank' ) && isfield( control, 'study_variant' ) && ...
    isfield( control, 'study_tag' ) && strcmp( control.study_tag, study_tag ), ...
    'RankStudyPlot:Configuration', 'Missing or inconsistent saved rank-study controls.' );
validateattributes( control.initial_rank, {'numeric'}, {'scalar', 'integer', 'positive'} );
validateattributes( control.rank_increment, {'numeric'}, {'scalar', 'integer', 'positive'} );
validateattributes( control.max_rank, {'numeric'}, {'scalar', 'integer', '>=', control.initial_rank} );
assert( saved_ranks( first )==control.initial_rank, ...
    'RankStudyPlot:InitialRank', 'The saved initial rank is missing or mixed with another run.' );
expected_ranks = control.initial_rank:control.rank_increment:control.max_rank;
ranks = [ ];
files = {};
stages = {};
for j = 1:numel( expected_ranks )
    K = expected_ranks( j );
    files{j} = fullfile( result_dir, sprintf( '%sK%d_autoRankStudy_%s.mat', prefix, K, study_tag ) );
    assert( isfile( files{j} ), 'RankStudyPlot:Missing', 'Missing %s', files{j} );
    data = load( files{j}, 'history' );
    s = data.history;
    problem_parameters = rmfield( s.pars_problem, 'K' );
    first_problem_parameters = rmfield( first_stage.pars_problem, 'K' );
    solver_parameters = rmfield( s.pars_RMAR1, 'lambda_0' );
    first_solver_parameters = rmfield( first_stage.pars_RMAR1, 'lambda_0' );
    assert( strcmp( normalizeProblemType( s.pars_problem.problem_type ), problem_type ) && ...
        ( is_lyap || s.pars_problem.lambda==10 ) && s.pars_problem.K==K && ...
        s.pars_ML.lev_finest==10 && s.pars_ML.lev_coarsest==4 && ...
        isequaln( s.rank_control, control ) && isequaln( s.pars_ML, first_stage.pars_ML ) && ...
        isequaln( problem_parameters, first_problem_parameters ) && ...
        isequaln( solver_parameters, first_solver_parameters ) && ...
        isequaln( s.study, first_stage.study ) && ...
        isequaln( s.pre, first_stage.pre ) && isequaln( s.post, first_stage.post ) && ...
        isequaln( s.coarse, first_stage.coarse ), ...
        'RankStudyPlot:Configuration', 'Saved stages have inconsistent configurations.' );
    assert( strcmp( s.method, sprintf( 'RMAR1 %s rank study %s', problem_type, control.study_variant ) ) && ...
        strcmp( s.study.variant, control.study_variant ) && ...
        ~s.rank_decision.reference_used_for_control && ...
        ( s.output.rank_plateau || s.output.converged ), ...
        'RankStudyPlot:Decision', 'Invalid automatic rank decision.' );
    if j > 1
        assert( s.continuation.from_rank==ranks( j-1 ) && ...
            strcmpi( s.continuation.source_file, files{j-1} ), ...
            'RankStudyPlot:Lineage', 'Wrong rank-continuation predecessor.' );
    else
        assert( s.continuation.from_rank==0 && isempty( s.continuation.source_file ), ...
            'RankStudyPlot:Lineage', 'The initial stage is not the beginning of this run.' );
    end
    assert( isequal( s.outer.iteration, 0:s.output.iter ) && ...
        numel( s.outer.rel_err_full )==s.output.iter+1 && ...
        all( isfinite( s.outer.rel_err_full ) ) && all( s.outer.rel_err_full>0 ) && ...
        all( s.outer.rel_err_full>=s.rank_floor-1e-12 ) && ...
        isfinite( s.rank_floor ) && s.rank_floor>0, ...
        'RankStudyPlot:History', 'Invalid error trajectory or approximation bound.' );
    ranks( j ) = K;
    stages{j} = s;
    if strcmp( s.rank_decision.action, 'terminate' )
        assert( s.rank_decision.ambient_gradnorm<=control.ambient_gradient_tolerance, ...
            'RankStudyPlot:Termination', 'The final ambient-gradient criterion is not satisfied.' );
        break;
    end
    assert( strcmp( s.rank_decision.action, 'increase' ) && ...
        s.rank_decision.ambient_gradnorm>control.ambient_gradient_tolerance, ...
        'RankStudyPlot:Decision', 'Unexpected rank decision at K=%d.', K );
end
at_rank_cap = ranks( end )==control.max_rank && strcmp( stages{end}.rank_decision.action, 'increase' );
assert( strcmp( stages{end}.rank_decision.action, 'terminate' ) || ( allow_rank_cap && at_rank_cap ), ...
    'RankStudyPlot:Incomplete', 'The saved study has not reached its automatic rank stop.' );
fixed = [ ];
if nargin>=3 && ~isempty( fixed_rank_file )
    data = load( fixed_rank_file, 'history' );
    fixed = data.history;
    fixed_rank = fixed.pars_problem.K;
    stage_index = find( ranks==fixed_rank, 1 );
    assert( ~isempty( stage_index ) && strcmp( fixed.method, sprintf( 'RMAR1 %s fixed rank', problem_type ) ) && ...
        strcmpi( fixed.adaptive_source_file, files{1} ) && ...
        isequaln( rmfield( fixed.pars_problem, 'K' ), rmfield( first_stage.pars_problem, 'K' ) ) && ...
        isequaln( fixed.pars_ML, first_stage.pars_ML ) && ...
        isequaln( fixed.pars_RMAR1, first_stage.pars_RMAR1 ) && ...
        isequaln( fixed.pre, first_stage.pre ) && isequaln( fixed.post, first_stage.post ) && ...
        isequaln( fixed.coarse, first_stage.coarse ) && ...
        strcmpi( fixed.reference_file, first_stage.reference_file ) && ...
        fixed.rank_floor==stages{stage_index}.rank_floor, ...
        'RankStudyPlot:FixedConfiguration', 'The fixed-rank solve must match the initial study controls and reference.' );
    assert( isequal( fixed.outer.iteration, 0:fixed.output.iter ) && ...
        numel( fixed.outer.rel_err_full )==fixed.output.iter+1 && ...
        all( isfinite( fixed.outer.rel_err_full ) & fixed.outer.rel_err_full>0 ), ...
        'RankStudyPlot:FixedHistory', 'Invalid fixed-rank error trajectory.' );
end
if plot_time
    stage_times = cell( size( stages ) );
    setup_seconds = zeros( size( stages ) );
    solver_seconds = zeros( size( stages ) );
    adaptive_time = 0;
    for j = 1:numel( stages )
        [ cycle_times, setup_seconds( j ), solver_seconds( j ) ] = timedStage( stages{j}, j == 1 );
        stage_times{j} = ( adaptive_time+setup_seconds( j ) )+cycle_times;
        adaptive_time = ( adaptive_time+setup_seconds( j ) )+solver_seconds( j );
    end
    if ~isempty( fixed )
        [ cycle_times, fixed_setup_seconds, fixed_solver_seconds ] = timedStage( fixed, true );
        fixed_times = fixed_setup_seconds+cycle_times;
        fixed_time = fixed_setup_seconds+fixed_solver_seconds;
    end
end
cap20_tag = 'arcCoarseStartRank1Ambient1e10RankCap20';
paper_lyap = is_lyap && strcmp( study_tag, 'arcConvergenceStartRank1Ambient1e10' );
paper_npde = ~is_lyap && ( strcmp( study_tag, cap20_tag ) || startsWith( study_tag, [ cap20_tag, '_' ] ) );
match_lyap_format = ~plot_time && isempty( fixed ) && ( paper_lyap || paper_npde );
if match_lyap_format
    fig = figure( 'Color', 'w', 'Units', 'points', 'Position', [ 40 40 457.5 506.5 ] );
else
    fig = figure( 'Color', 'w', 'Units', 'normalized', ...
        'OuterPosition', [ 0 0.05 0.50 0.95 ] );
end
ax = axes( 'Parent', fig );
hold( ax, 'on' );
grid( ax, 'on' );
box( ax, 'on' );
ax.Toolbar.Visible = 'off';
run( fullfile( root, 'utils_RMLAR', 'options_plot.m' ) );
colors = [ Cerulean; Cherry; Moss; Purple; Merigold; Teal; Cobalt; Mauve; darkgray ];
markers = {'o', 's', 'd', 'v', '^', '>', 'p', 'h', '<'};
line_styles = {'-', '--', ':', '-.', '-', '--'};
if show_rank_bounds
    % Draw the approximation bounds first so the convergence curves stay visible.
    for j = 1:numel( stages )
        color_index = mod( j-1, size( colors, 1 ) )+1;
        label_alignment = 'left';
        if match_lyap_format && paper_npde && ismember( ranks( j ), [ 7 9 ] )
            label_alignment = 'right';
        elseif match_lyap_format && ( ( paper_lyap && ranks( j )==14 ) || ( paper_npde && ismember( ranks( j ), [ 14 16 ] ) ) )
            label_alignment = 'center';
        end
        yline( ax, stages{j}.rank_floor, ':', sprintf( 'best $r = %d$', ranks( j ) ), ...
            'Color', colors( color_index, : ), 'LineWidth', 1, ...
            'Interpreter', 'latex', 'FontSize', 16, ...
            'LabelHorizontalAlignment', label_alignment, 'LabelVerticalAlignment', 'bottom', ...
            'HandleVisibility', 'off', 'Tag', 'best_rank_reference' );
    end
end

offset = 0;
for j = 1:numel( stages )
    s = stages{j};
    x = offset+s.outer.iteration( : );
    if plot_time
        x = stage_times{j};
    end
    y = s.outer.rel_err_full( : );
    marker_stride = max( 10, ceil( numel( x )/12 ) );
    marker_indices = unique( [ 1:marker_stride:numel( x ), numel( x ) ] );
    color_index = mod( j-1, size( colors, 1 ) )+1;
    marker_index = mod( j-1, numel( markers ) )+1;
    style_index = mod( j-1, numel( line_styles ) )+1;
    semilogy( ax, x, y, 'Color', colors( color_index, : ), ...
        'LineStyle', line_styles{style_index}, 'LineWidth', 1.7, ...
        'Marker', markers{marker_index}, 'MarkerSize', 9, 'MarkerFaceColor', 'none', ...
        'MarkerIndices', marker_indices, ...
        'DisplayName', sprintf( '$r = %d$', ranks( j ) ) );
    if j > 1
        xline( ax, x( 1 ), ':', 'Color', [ .7 .7 .7 ], ...
            'HandleVisibility', 'off' );
    end
    fprintf( 'K=%d: cumulative cycles %d -> %d, err-X %.8e -> %.8e, floor %.8e\n', ...
        ranks( j ), offset, offset+s.output.iter, y( 1 ), y( end ), s.rank_floor );
    offset = offset+s.output.iter;
end
axis_limit = offset;
axis_label = 'Cumulative RMAR1 cycles $k$';
if plot_time
    axis_limit = adaptive_time;
    axis_label = 'Elapsed time (s)';
    fprintf( 'Adaptive elapsed time: %.6f s (coarse setup %.6f s, rank enrichment %.6f s, RMAR1 %.6f s).\n', ...
        adaptive_time, setup_seconds( 1 ), sum( setup_seconds( 2:end ) ), sum( solver_seconds ) );
end
suffix = '';
if ~isempty( fixed )
    x = fixed.outer.iteration;
    if plot_time
        x = fixed_times;
        axis_limit = max( adaptive_time, fixed_time );
        fprintf( 'Fixed rank %d elapsed time: %.6f s (coarse setup %.6f s, RMAR1 %.6f s).\n', ...
            fixed_rank, fixed_time, fixed_setup_seconds, fixed_solver_seconds );
    else
        axis_limit = max( offset, fixed.output.iter );
    end
    y = fixed.outer.rel_err_full;
    marker_indices = unique( [ 1:max( 4, ceil( numel( x )/10 ) ):numel( x ), numel( x ) ] );
    semilogy( ax, x, y, 'Color', [ .12 .12 .12 ], 'LineStyle', '--', ...
        'LineWidth', 2, 'Marker', 'x', 'MarkerSize', 8, 'MarkerIndices', marker_indices, ...
        'DisplayName', sprintf( 'Fixed $r = %d$', fixed_rank ) );
    suffix = sprintf( '_vsFixedRank%d', fixed_rank );
    files{end+1} = fixed_rank_file;
end
if plot_time
    suffix = [ suffix, '_elapsedTime' ];
end
if ~show_rank_bounds
    suffix = [ suffix, '_noRankBounds' ];
end
if axis_limit == 0
    axis_limit = 1;
end
set( ax, 'YScale', 'log', 'FontSize', 20, ...
    'TickLabelInterpreter', 'latex', 'YMinorGrid', 'on' );
xlabel( ax, axis_label, 'Interpreter', 'latex', 'FontSize', 22 );
ylabel( ax, 'err-$X$', 'Interpreter', 'latex', 'FontSize', 22 );
if plot_time
    axis_limit = 1.06*axis_limit;
elseif match_lyap_format
    axis_limit = 1.035*axis_limit;
end
xlim( ax, [ 0 axis_limit ] );
if match_lyap_format
    ylim( ax, [ 1e-10 1 ] );
    yticks( ax, 10.^( -10:2:0 ) );
end
legend_location = 'northeast';
if match_lyap_format && ~show_rank_bounds
    legend_location = 'southwest';
end
lgd = legend( ax, 'Location', legend_location, 'Interpreter', 'latex', 'FontSize', 16 );
if ( ~is_lyap || numel( stages )>6 ) && ( ~plot_time || is_lyap )
    lgd.NumColumns = 2;
end
lgd.Title.String = sprintf( '%s, $\\ell_{\\mathrm{f}} = 10$', getProblemPlotLabel( problem_type ) );
if at_rank_cap
    lgd.Title.String = [ lgd.Title.String, ' (rank cap)' ];
end
lgd.Title.Interpreter = 'latex';
lgd.Title.FontSize = 16;
set( fig, 'UserData', struct( 'source_files', {files}, 'study_tag', study_tag, ...
    'study_variant', control.study_variant, 'rank_control', control, 'total_cycles', offset ) );
plot_dir = fullfile( root, 'plots' );
if ~isfolder( plot_dir )
    mkdir( plot_dir );
end
plot_tag = study_tag;
if strcmp( study_tag, 'arcConvergenceStartRank1Ambient1e10' )
    plot_tag = 'arcCoarseStartRank1Ambient1e10';
end
output_file = fullfile( plot_dir, sprintf( 'RMAR1_ErrX_%s_lev10_autoRankStudy_%s%s.pdf', ...
    problem_type, plot_tag, suffix ) );
if match_lyap_format
    % Match the physical size of the companion LYAP PDF.
    exportgraphics( fig, output_file, 'ContentType', 'vector', 'Units', 'points', ...
        'Width', 438, 'Height', 481, 'PreserveAspectRatio', 'off' );
else
    exportgraphics( fig, output_file, 'ContentType', 'vector' );
end
fprintf( 'Total: %d solver cycles. Saved PDF: %s\n', offset, output_file );
end

function [ cycle_times, setup_seconds, solver_seconds ] = timedStage( history, is_initial )
% The time at iteration zero starts after setup, which has no saved err-X samples.
setup_field = 'elapsed_study_seconds';
if is_initial
    setup_field = 'seconds';
end
assert( isfield( history, 'initialization' ) && isfield( history.initialization, setup_field ) && ...
    isfield( history.outer, 'time' ) && isfield( history.output, 'time' ), ...
    'RankStudyPlot:MissingTiming', 'Missing saved timing at rank %d.', history.pars_problem.K );
setup_seconds = history.initialization.( setup_field );
solver_seconds = history.output.time;
cycle_times = history.outer.time( : );
assert( isnumeric( setup_seconds ) && isreal( setup_seconds ) && isscalar( setup_seconds ) && ...
    isfinite( setup_seconds ) && setup_seconds>=0 && ...
    isnumeric( solver_seconds ) && isreal( solver_seconds ) && isscalar( solver_seconds ) && ...
    isfinite( solver_seconds ) && solver_seconds>=0 && ...
    isnumeric( cycle_times ) && isreal( cycle_times ) && ...
    numel( cycle_times )==numel( history.outer.iteration ) && cycle_times( 1 )==0 && ...
    all( isfinite( cycle_times ) ) && all( diff( cycle_times )>=0 ) && cycle_times( end )<=solver_seconds, ...
    'RankStudyPlot:Timing', 'Invalid saved timing at rank %d.', history.pars_problem.K );
if numel( cycle_times )>1
    cycle_times( end ) = solver_seconds;
end
end
