function [ files ] = Driver_Plot_RAR1_RMAR1( matFile, visible )

% function [ files ] = Driver_Plot_RAR1_RMAR1( matFile, visible )
% Purpose: Reruns the two 2/10 RAR1/RMAR1 comparisons or replots a saved run.
% Created:     Not recorded
% Last change: 2026.11.19

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% files = Driver_Plot_RAR1_RMAR1( )
% With no matFile, reruns LYAP and NPDE (lambda=10) at finest level 10
% using the RMGLS benchmark settings (2 pre- and 10 postsmoothing steps)
% and generates missing rank-5 reference solutions.
% RAR1 runs toward the common gradient tolerance with unlimited trials and
% wall time. These plots are saved in plots.
% Returns files.LYAP and files.NPDE with iteration, runtime, and MAT paths.
% With a matFile, replots that comparison and returns its plot files.
% Visible defaults to 'on'; pass [ ] and 'off' to run both with hidden figures.

root = fileparts( mfilename( 'fullpath' ) );
originalPath = path;
restorePath = onCleanup( @( ) path( originalPath ) );
if nargin < 2 || isempty( visible )
    visible = 'on';
end
if nargin < 1 || isempty( matFile )
    % Apply the manuscript comparison settings.
    rmar1_parameters = struct( 'lambda_0', 1e-6, 'lambda_min', 1e-10 );
    rar1_options = struct( 'maxtime', Inf, 'use_wall_clock', true );
    lev_finest = 10;
    settings = struct( 'lambda', 10, 'lev_finest', lev_finest, 'presmooth', 2, 'postsmooth', 10, ...
        'tolgradnorm', 1e-7, 'rmar1_parameters', rmar1_parameters, ...
        'rar1_maxiter', Inf, 'rar1_options', rar1_options, 'run_order', 'rmar1_then_rar1', ...
        'plot_directory', fullfile( root, 'plots' ), ...
        'figure_visible', visible );
    for problem_type = {'LYAP', 'NPDE'}
        settings.problem_type = problem_type{1};
        comparison = Driver_Comparison_RAR1_RMAR1( settings );
        files.( problem_type{1} ) = comparison.files.plots;
        files.( problem_type{1} ).result_mat = comparison.files.result_mat;
    end
    return;
end
assert( ( ischar( matFile ) && isrow( matFile ) ) || ...
    ( isstring( matFile ) && isscalar( matFile ) && ~ismissing( matFile ) ), ...
    'RAR1RMAR1Plot:MATPath', 'matFile must be a path text scalar.' );
matFile = char( matFile );
assert( isfile( matFile ), 'RAR1RMAR1Plot:MissingMAT', 'MAT file not found: %s.', matFile );
[ ~, ~, extension ] = fileparts( matFile );
assert( strcmpi( extension, '.mat' ), 'RAR1RMAR1Plot:MATPath', 'matFile must have extension .mat.' );
saved = load( matFile, 'comparison' );
assert( isfield( saved, 'comparison' ) && isstruct( saved.comparison ) && ...
    isscalar( saved.comparison ) && isfield( saved.comparison, 'files' ) && ...
    isstruct( saved.comparison.files ) && isscalar( saved.comparison.files ) && ...
    isfield( saved.comparison.files, 'plot_stem' ), ...
    'RAR1RMAR1Plot:Schema', ...
    'MAT must contain comparison with comparison.files.plot_stem.' );
addpath( fullfile( root, 'utils_RMLAR' ) );
files = plotComparisonRAR1RMAR1( saved.comparison, ...
    saved.comparison.files.plot_stem, visible );
fprintf( 'Replotted saved comparison: %s\n', matFile );
fprintf( 'Iteration PDF: %s\n', files.iteration_pdf );
if ~isempty( files.runtime_pdf )
    fprintf( 'Runtime PDF: %s\n', files.runtime_pdf );
end
end
