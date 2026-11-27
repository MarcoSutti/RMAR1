function [ outputs ] = reproduceRMAR1Manuscript( manopt_root, group )

% Compute the numerical data and export the manuscript figures and runtime tables.
% Pass the Manopt 8.0 installation directory, or [] if it is on the path.
% Select 'figures', 'convergence', 'mesh', 'comparison', 'rank', or 'runtime'
% to run part of the default 'all' workflow.

if nargin < 1
    manopt_root = [];
end
if nargin < 2 || isempty( group )
    group = 'all';
end
groups = {'convergence', 'mesh', 'comparison', 'rank', 'runtime'};
group = validatestring( group, [{'all', 'figures'}, groups] );
root = fileparts( mfilename( 'fullpath' ) );
saved_path = path;
saved_visibility = get( groot, 'DefaultFigureVisible' );
cleanup = onCleanup( @( ) restoreSession( saved_path, saved_visibility ) );
setupRMLARPath( root, manopt_root );
set( groot, 'DefaultFigureVisible', 'off' );
switch group
    case 'all'
        selected = groups;
    case 'figures'
        selected = groups( 1:end-1 );
    otherwise
        selected = {group};
end
outputs = struct( );
for job = selected
    switch job{1}
        case 'convergence'
            outputs.convergence = reproduceConvergence( );
        case 'mesh'
            outputs.mesh = reproduceRMAR1MeshFigures( );
        case 'comparison'
            files = Driver_Plot_RAR1_RMAR1( [ ], 'off' );
            outputs.comparison = {files.LYAP.iteration_pdf; files.NPDE.iteration_pdf; ...
                files.LYAP.runtime_pdf; files.NPDE.runtime_pdf};
        case 'rank'
            outputs.rank = reproduceRank( );
        case 'runtime'
            outputs.runtime = runRMAR1RuntimeTable( root );
    end
end
end

function [ files ] = reproduceConvergence( )
files = cell( 6, 1 );
problem_types = {'LYAP', 'NPDE', 'SACE'};
for j = 1:numel( problem_types )
    settings = struct( 'pars_problem', struct( 'problem_type', problem_types{j} ), ...
        'figure_visible', 'off', 'execution', 'reuse' );
    [ files{j}, files{j+3} ] = runRMAR1ConvergenceBehavior( settings );
end
end

function [ files ] = reproduceRank( )
problem_types = {'LYAP', 'NPDE'};
tags = {'arcConvergenceStartRank1Ambient1e10', 'arcCoarseStartRank1Ambient1e10RankCap20'};
caps = [ 15 20 ];
files = cell( 2, 1 );
for j = 1:numel( problem_types )
    config = struct( 'study_tag', tags{j}, 'max_rank', caps( j ) );
    Driver_RMAR1_AutoRankStudy( problem_types{j}, config );
    files{j} = Driver_Plot_RMAR1_AutoRankStudy( problem_types{j}, tags{j}, [ ], 'cycles', false, false );
end
end

function restoreSession( saved_path, saved_visibility )
path( saved_path );
set( groot, 'DefaultFigureVisible', saved_visibility );
end
