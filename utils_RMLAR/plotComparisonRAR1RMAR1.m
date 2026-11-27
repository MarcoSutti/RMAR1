function [ files ] = plotComparisonRAR1RMAR1( comparison, outputStem, visible )

% function [ files ] = plotComparisonRAR1RMAR1( comparison, outputStem, visible )
% Purpose: Plots and exports the saved RAR1 and RMAR1 convergence histories
%          with their common initial gradient norm and fixed-rank reference.
% Created:     Not recorded
% Last change: 2026.11.02

%   Oct 28, 2026:
%       Use lowercase finest-level subscripts in plot labels.

%   Oct 27, 2026:
%       Label relative objective error as err-$f$. Existing data are unchanged.
%

%   Oct 26, 2026:
%       Export PDF filenames without the redundant _iteration suffix.
%       Use the shared colours defined by options_plot.m.

%   Oct 24, 2026:
%       Updated displayed rank and outer-iteration notation to r and j.
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% files = plotComparisonRAR1RMAR1(comparison, absoluteOutputStem, visible)
% Exports vector PDFs against iteration and available cumulative solver time.
% The runtime plot uses a logarithmic time axis and omits time zero.
% Histories contain iteration, cost and gradnorm vectors, including k=0.
% The two methods use
% the same initial gradient norm and fixed-rank reference objective value.
%
% Only exact zero relative metrics receive a display floor: one tenth of the
% smallest positive finite metric across both methods, bounded below by
% realmin. Positive values are preserved, including positive subnormals.
% Nonfinite metrics are omitted. Raw metrics and these display decisions are
% saved in figure UserData and files.plot_metadata; solver data are unchanged.
% RAR1 plots include successful steps only; RMAR1 iterations are outer cycles;
% iteration counts therefore represent different amounts of work.

if nargin < 3 || isempty( visible )
    visible = 'on';
end
visible = textScalar( visible, 'visible' );
assert( any( strcmp( visible, {'on', 'off'} ) ), 'RAR1RMAR1Plot:Visible', ...
    'visible must be ''on'' or ''off''.' );
outputStem = textScalar( outputStem, 'outputStem' );
assert( isAbsolutePath( outputStem ), 'RAR1RMAR1Plot:OutputPath', ...
    'outputStem must be an absolute path without an extension.' );
[ outputDir, outputName, extension ] = fileparts( outputStem );
assert( isempty( extension ), 'RAR1RMAR1Plot:OutputExtension', ...
    'outputStem must not contain a file extension.' );
% Also normalize stems from older saved comparisons when replotting.
outputName = regexprep( outputName, '_\d{8}_\d{9}$', '' );

assert( isstruct( comparison ) && isscalar( comparison ), ...
    'RAR1RMAR1Plot:Schema', 'comparison must be a scalar structure.' );
requireFields( comparison, {'problem', 'levels', 'reference', 'initial', 'rar1', 'rmar1'} );
requireFields( comparison.problem, {'problem_type', 'K', 'retr_type'} );
requireFields( comparison.levels, {'lev_finest', 'lev_coarsest'} );
requireFields( comparison.reference, {'cost'} );
requireFields( comparison.initial, {'gradnorm'} );
requireFields( comparison.rar1, {'history'} );
requireFields( comparison.rmar1, {'history', 'pre_options', 'post_options'} );
requireFields( comparison.rmar1.pre_options, {'maxiter'} );
requireFields( comparison.rmar1.post_options, {'maxiter'} );
preSteps = comparison.rmar1.pre_options.maxiter;
postSteps = comparison.rmar1.post_options.maxiter;
validateattributes( preSteps, {'numeric'}, {'real', 'finite', 'scalar', 'integer', 'nonnegative'} );
validateattributes( postSteps, {'numeric'}, {'real', 'finite', 'scalar', 'integer', 'nonnegative'} );
% Separate smoothing experiments, including replotting older saved results.
outputName = regexprep( outputName, '_pre\d+_post\d+$', '' );
outputStem = fullfile( outputDir, sprintf( '%s_pre%d_post%d', outputName, preSteps, postSteps ) );
problemType = normalizeProblemType( textScalar( comparison.problem.problem_type, 'problem_type' ) );
assert( any( strcmp( problemType, {'LYAP', 'NPDE'} ) ), ...
    'RAR1RMAR1Plot:Problem', 'The comparison must use LYAP or NPDE.' );
if ~strcmp( problemType, 'LYAP' )
    requireFields( comparison.problem, {'lambda'} );
    validateattributes( comparison.problem.lambda, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'positive'} );
end
validateattributes( comparison.problem.K, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'} );
textScalar( comparison.problem.retr_type, 'retr_type' );
validateattributes( comparison.levels.lev_finest, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'} );
validateattributes( comparison.levels.lev_coarsest, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'} );
assert( comparison.levels.lev_finest >= comparison.levels.lev_coarsest, ...
    'RAR1RMAR1Plot:Levels', 'The finest level must be >= the coarsest level.' );
referenceCost = comparison.reference.cost;
validateattributes( referenceCost, {'numeric'}, {'real', 'finite', 'scalar', 'nonzero'} );
initialGradnorm = comparison.initial.gradnorm;
validateattributes( initialGradnorm, {'numeric'}, {'real', 'finite', 'scalar', 'positive'} );

rar = readHistory( comparison.rar1.history, 'RAR1' );
requireFields( comparison.rar1, {'info'} );
info = comparison.rar1.info;
assert( numel( info )==numel( rar.iteration ) && isfield( info, 'accepted' ), ...
    'RAR1RMAR1Plot:Acceptance', 'RAR1 history requires matching trial acceptance flags.' );
keep = logical( [ info.accepted ] );
keep( 1 ) = true; % Always retain the shared initial point.
rar.trial_iteration = rar.iteration( keep );
rar.cost = rar.cost( keep );
rar.gradnorm = rar.gradnorm( keep );
if isfield( rar, 'time' )
    rar.time = rar.time( keep );
end
rar.iteration = ( 0:nnz( keep )-1 )';
rmar = readHistory( comparison.rmar1.history, 'RMAR1' );
assert( sameValue( rar.gradnorm( 1 ), initialGradnorm ) && ...
    sameValue( rmar.gradnorm( 1 ), initialGradnorm ), ...
    'RAR1RMAR1Plot:InitialGradient', ...
    'Both initial gradient norms must match comparison.initial.gradnorm.' );
assert( sameValue( rar.cost( 1 ), rmar.cost( 1 ) ), ...
    'RAR1RMAR1Plot:InitialCost', 'Both histories must start with the same cost.' );

rar.relative_gradient = rar.gradnorm / initialGradnorm;
rmar.relative_gradient = rmar.gradnorm / initialGradnorm;
rar.relative_objective_gap = abs( ( rar.cost-referenceCost ) / abs( referenceCost ) );
rmar.relative_objective_gap = abs( ( rmar.cost-referenceCost ) / abs( referenceCost ) );
raw = {rmar.relative_gradient, rmar.relative_objective_gap, ...
       rar.relative_gradient, rar.relative_objective_gap};
allMetrics = vertcat( raw{:} );
positive = allMetrics( isfinite( allMetrics ) & allMetrics > 0 );
zeroCount = sum( isfinite( allMetrics ) & allMetrics == 0 );
invalidCount = sum( ~isfinite( allMetrics ) );
assert( ~isempty( positive ), 'RAR1RMAR1Plot:NoPositiveData', ...
    'The histories contain no positive finite relative metrics.' );
logFloor = [ ];
if zeroCount > 0
    logFloor = max( realmin( 'double' ), min( positive )/10 );
end
displayMetrics = raw;
for j = 1:numel( raw )
    invalid = ~isfinite( raw{j} ) | raw{j} < 0;
    displayMetrics{j}( invalid ) = NaN;
    if zeroCount > 0
        displayMetrics{j}( raw{j} == 0 ) = logFloor;
    end
end

labels = {'R-grad, RMAR1', ...
          'err-$f$, RMAR1', ...
          'R-grad, RAR1', ...
          'err-$f$, RAR1'};
legendHeading = sprintf( '%s, $\\ell_{\\mathrm{f}}=%d$, $r=%d$', ...
    getProblemPlotLabel( problemType ), comparison.levels.lev_finest, comparison.problem.K );
smoothingHeading = sprintf( 'pre/post steps: %d/%d', preSteps, postSteps );
legendTitle = {legendHeading, smoothingHeading};
workNote = [ 'RAR1: successful steps only (rejected trials omitted); ' ...
            'RMAR1: outer multilevel cycles. Work per iteration differs.' ];
displayNote = '';
if zeroCount > 0
    displayNote = sprintf( '%d exact zero values shown at %.3g.', zeroCount, logFloor );
end
if invalidCount > 0
    displayNote = strtrim( sprintf( '%s %d nonfinite values omitted.', ...
        displayNote, invalidCount ) );
end
metadata = struct( 'problem', comparison.problem, 'levels', comparison.levels, ...
    'reference_cost', referenceCost, 'initial_gradnorm', initialGradnorm, ...
    'labels', {labels}, 'legend_title', {legendTitle}, ...
    'pre_steps', preSteps, 'post_steps', postSteps, ...
    'log_floor', logFloor, 'zero_count', zeroCount, ...
    'invalid_count', invalidCount, 'display_note', displayNote, ...
    'iteration_note', workNote, 'rar1', rar, 'rmar1', rmar );
files = struct( 'plot_stem', outputStem, ...
    'iteration_pdf', [ outputStem '.pdf' ], 'runtime_pdf', '', ...
    'log_floor', logFloor, 'plot_metadata', metadata );
if ~isfolder( outputDir )
    mkdir( outputDir );
end

iterationFigure = makeFigure( {rmar.iteration, rmar.iteration, ...
    rar.iteration, rar.iteration}, displayMetrics, metadata, visible, 'iteration' );
saveFigure( iterationFigure, files.iteration_pdf );
if strcmp( visible, 'off' )
    close( iterationFigure );
end
if isfield( rar, 'time' ) && isfield( rmar, 'time' )
    files.runtime_pdf = [ outputStem '_runtime.pdf' ];
    runtimeFigure = makeFigure( {rmar.time, rmar.time, rar.time, rar.time}, ...
        displayMetrics, metadata, visible, 'runtime' );
    saveFigure( runtimeFigure, files.runtime_pdf );
    if strcmp( visible, 'off' )
        close( runtimeFigure );
    end
end
end

function [ fig ] = makeFigure( coordinates, metrics, metadata, visible, plotKind )
isRuntime = strcmp( plotKind, 'runtime' );
options_plot;
fig = figure( 'Color', 'w', ...
    'WindowStyle', 'normal', 'WindowState', 'normal', ...
    'Visible', visible, 'Name', sprintf( 'RAR1 versus RMAR1 %s: %s', ...
        getProblemPlotLabel( metadata.problem.problem_type ), plotKind ), ...
    'NumberTitle', 'off' );
% Match the physical canvas of the convergence-behavior manuscript figures.
figurePosition = [ 1 36 517.5 603 ];
drawnow;
set( fig, 'Units', 'points', 'Position', figurePosition );
drawnow;
axesPosition = get( groot, 'defaultAxesPosition' );
if ~isempty( metadata.display_note )
    axesPosition = [ 0.14 0.185 0.825 0.775 ];
end
ax = axes( 'Parent', fig, 'Position', axesPosition );
hold( ax, 'on' );
colors = [ Periwinkle; Mauve; Lime; Olive ];
markers = {'o', 's', 'o', 's'};
lineStyles = {'-', '-', 'none', 'none'};
markerSizes = [ 10 11 10 11 ];
lineWidths = [ 1.50 1.50 1.50 1.50 ];
handles = gobjects( 1, 4 );
for j = 1:4
    edgeColor = [ 0 0 0 ];
    faceColor = colors( j, : );
    if isRuntime
        coordinates{j}( coordinates{j} == 0 ) = NaN;
    end
    handles( j ) = semilogy( ax, coordinates{j}, metrics{j}, ...
        'LineStyle', lineStyles{j}, 'Marker', markers{j}, 'Color', faceColor, ...
        'LineWidth', lineWidths( j ), 'MarkerSize', markerSizes( j ), ...
        'MarkerEdgeColor', edgeColor, 'MarkerFaceColor', faceColor );
end
set( ax, 'YScale', 'log', 'FontSize', 20, ...
    'TickLabelInterpreter', 'latex', 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', ...
    'XMinorGrid', 'off', 'YMinorGrid', 'off', 'SortMethod', 'childorder' );
uistack( handles( 1:2 ), 'top' );
ax.Toolbar.Visible = 'off';
if isRuntime
    xLabel = 'Cumulative solver wall time (s)';
    set( ax, 'XScale', 'log' );
    positiveTimes = vertcat( coordinates{:} );
    positiveTimes = positiveTimes( positiveTimes > 0 );
    if ~isempty( positiveTimes )
        xlim( ax, [ min( positiveTimes )/1.1, 1.1*max( positiveTimes ) ] );
    end
else
    xLabel = 'RMAR1 cycle / RAR1 iteration $k$';
    xMax = 30;
    xlim( ax, [ 0, xMax ] );
    xticks( ax, 0:5:xMax );
end
note = metadata.display_note;
xlabel( ax, xLabel, 'Interpreter', 'latex', 'FontSize', 22 );
ylabel( ax, 'err-$f$, \quad R-grad', 'Interpreter', 'latex', 'FontSize', 22 );
positiveMetrics = vertcat( metrics{:} );
positiveMetrics = positiveMetrics( isfinite( positiveMetrics ) & positiveMetrics>0 );
yLimits = [ 10^floor( log10( min( positiveMetrics ) ) ), 10^ceil( log10( max( positiveMetrics ) ) ) ];
if yLimits( 1 ) < yLimits( 2 )
    ylim( ax, yLimits );
end
makeGroupedLegend( fig, ax, handles, metadata.legend_title );
if ~isempty( note )
    annotation( fig, 'textbox', [ 0.14 0.015 0.825 0.085 ], 'String', note, ...
        'Interpreter', 'none', 'FontName', 'Times New Roman', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'EdgeColor', 'none', 'FitBoxToText', 'off' );
end
metadata.plot_kind = plotKind;
metadata.x_label = xLabel;
metadata.y_label = 'err-$f$, \quad R-grad';
set( fig, 'UserData', metadata );
set( fig, 'Units', 'points', 'Position', figurePosition );
drawnow;
end

function makeGroupedLegend( fig, ax, handles, heading )
% Draw the grouped key in points so its fonts and markers match the plot.
fontSize = 16;
rowHeight = 26;
headerHeight = 52;
bodyTop = headerHeight+8;
groupGap = 10;
padding = 10;
legendAx = axes( 'Parent', fig, 'Units', 'points', 'Visible', 'off', ...
    'HandleVisibility', 'off', 'HitTest', 'off', 'YDir', 'reverse', ...
    'Position', [ 0 0 400 200 ], 'XLim', [ 0 400 ], 'YLim', [ 0 200 ] );
hold( legendAx, 'on' );
headingText = text( legendAx, 0, 0, heading, 'Interpreter', 'latex', ...
    'FontSize', fontSize, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle' );
methodText = text( legendAx, 0, 0, 'RMAR1', 'Interpreter', 'latex', ...
    'FontSize', fontSize, 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'middle' );
metricText = text( legendAx, 0, 0, 'R-grad', 'Interpreter', 'latex', ...
    'FontSize', fontSize, 'VerticalAlignment', 'middle' );
drawnow;
headingExtent = headingText.Extent;
methodExtent = methodText.Extent;
metricExtent = metricText.Extent;
methodWidth = methodExtent( 3 );
bodyWidth = methodWidth+metricExtent( 3 )+70;
width = max( headingExtent( 3 )+2*padding, bodyWidth );
height = bodyTop+4*rowHeight+groupGap+padding;
set( legendAx, 'XLim', [ 0 width ], 'YLim', [ 0 height ] );
rectangle( legendAx, 'Position', [ 0 0 width height ], ...
    'FaceColor', 'w', 'EdgeColor', 'k', 'LineWidth', 0.5 );
plot( legendAx, [ 0 width ], [ headerHeight headerHeight ], 'k-', 'LineWidth', 0.5 );
% Keep text above the opaque background.
headingText.Position = [ width/2 headerHeight/2 0 ];
left = ( width-bodyWidth )/2+padding;
methodX = left+methodWidth;
markerX = methodX+28;
labelX = markerX+14;
methodText.Position = [ methodX bodyTop+rowHeight 0 ];
text( legendAx, methodX, bodyTop+3*rowHeight+groupGap, 'RAR1', ...
    'Interpreter', 'latex', 'FontSize', fontSize, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle' );
metricText.Position = [ labelX bodyTop+rowHeight/2 0 ];
for j = 1:4
    y = bodyTop+( j-0.5 )*rowHeight+floor( ( j-1 )/2 )*groupGap;
    plot( legendAx, markerX+[ -9, 0, 9 ], y*[ 1, 1, 1 ], ...
        'LineStyle', handles( j ).LineStyle, 'Color', handles( j ).Color, ...
        'Marker', handles( j ).Marker, 'MarkerIndices', 2, 'MarkerSize', handles( j ).MarkerSize, ...
        'MarkerEdgeColor', handles( j ).MarkerEdgeColor, ...
        'MarkerFaceColor', handles( j ).MarkerFaceColor, ...
        'LineWidth', handles( j ).LineWidth );
    if j>1
        label = 'R-grad';
        if mod( j, 2 )==0
            label = 'err-$f$';
        end
        text( legendAx, labelX, y, label, 'Interpreter', 'latex', ...
            'FontSize', fontSize, 'VerticalAlignment', 'middle' );
    end
end
% Two smooth left braces, each spanning the gradient and objective rows.
braceY = [ -1 -0.90 -0.22 -0.08 0 0.08 0.22 0.90 1 ];
braceX = [ 1 0.35 0.35 0.20 0 0.20 0.35 0.35 1 ];
samples = linspace( -1, 1, 100 );
for j = 1:2
    centerY = bodyTop+( 2*j-1 )*rowHeight+( j-1 )*groupGap;
    plot( legendAx, methodX+8+7*pchip( braceY, braceX, samples ), ...
        centerY+0.92*rowHeight*samples, 'k-', 'LineWidth', 1 );
end
uistack( [ headingText, methodText, metricText ], 'top' );
positionGroupedLegend( ax, legendAx, width, height );
fig.SizeChangedFcn = @( ~, ~ ) positionGroupedLegend( ax, legendAx, width, height );
fig.CurrentAxes = ax;
end

function positionGroupedLegend( ax, legendAx, width, height )
originalUnits = ax.Units;
ax.Units = 'points';
position = ax.Position;
ax.Units = originalUnits;
axesRight = position( 1 )+position( 3 );
left = axesRight-width-8;
legendAx.Position = [ left position( 2 )+8 width height ];
end

function saveFigure( fig, pdfFile )
figurePosition = [ 1 36 517.5 603 ];
% Let the figure window finish initialization before applying export bounds.
drawnow;
pause( 1 );
set( fig, 'Units', 'points', 'Position', figurePosition );
drawnow;
exportgraphics( fig, pdfFile, 'ContentType', 'vector', 'BackgroundColor', 'white' );
set( fig, 'Units', 'points', 'Position', figurePosition );
drawnow;
end

function [ history ] = readHistory( source, method )
requireFields( source, {'iteration', 'cost', 'gradnorm'} );
fields = {'iteration', 'cost', 'gradnorm'};
history = struct( );
for j = 1:numel( fields )
    value = source.( fields{j} );
    validateattributes( value, {'numeric'}, {'real', 'vector', 'nonempty'} );
    history.( fields{j} ) = double( value( : ) );
end
count = numel( history.iteration );
if isfield( source, 'time' )
    validateattributes( source.time, {'numeric'}, ...
        {'real', 'finite', 'vector', 'nonnegative', 'nondecreasing', 'numel', count} );
    history.time = double( source.time( : ) );
end
assert( all( cellfun( @( f ) numel( history.( f ) ) == count, fields ) ), ...
    'RAR1RMAR1Plot:HistoryLength', '%s history vectors must have equal lengths.', method );
assert( isequal( history.iteration, ( 0:count-1 )' ), ...
    'RAR1RMAR1Plot:Iteration', '%s iterations must be consecutive, starting at zero.', method );
assert( isfinite( history.cost( 1 ) ) && isfinite( history.gradnorm( 1 ) ) && ...
    history.gradnorm( 1 ) > 0 && ...
    all( history.gradnorm( isfinite( history.gradnorm ) ) >= 0 ), ...
    'RAR1RMAR1Plot:HistoryValues', '%s has an invalid initial value or negative gradient norm.', method );
end

function requireFields( value, fields )
assert( isstruct( value ) && isscalar( value ) && all( isfield( value, fields ) ), ...
    'RAR1RMAR1Plot:Schema', 'Missing or invalid comparison fields: %s.', strjoin( fields, ', ' ) );
end

function [ value ] = textScalar( value, label )
assert( ( ischar( value ) && isrow( value ) && ~isempty( value ) ) || ...
    ( isstring( value ) && isscalar( value ) && ~ismissing( value ) && strlength( value ) > 0 ), ...
    'RAR1RMAR1Plot:Text', '%s must be a nonempty text scalar.', label );
value = char( value );
end

function [ result ] = isAbsolutePath( value )
result = ~isempty( regexp( value, '^([A-Za-z]:[\\/]|\\\\|/)', 'once' ) );
end

function [ result ] = sameValue( a, b )
result = isfinite( a ) && isfinite( b ) && abs( a-b ) <= 32*eps( max( [ abs( a ), abs( b ), realmin ] ) );
end
