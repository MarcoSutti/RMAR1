function [ ref_full, is_loaded ] = loadFullSpaceReference( pars_problem, pars_ML, n_F )

% function [ ref_full, is_loaded ] = loadFullSpaceReference( pars_problem, pars_ML, n_F )
% Purpose: Loads and validates a full-space reference for the current
%          physical model and finest-level discretization.
% Created:     2026.09.13
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.13.

%   The reference must correspond to the same problem and finest-level
%   discretization used by the current experiment.

ref_full.X_ref_full = [ ];
ref_full.F_ref_full = NaN;
ref_full.norm_X_ref_full = NaN;
ref_full.gradnorm_ref_full = NaN;
ref_full.file_path = '';

is_loaded = false;

reference_directory = 'reference_solutions';
problem_type = normalizeProblemType( pars_problem.problem_type );

if ~strcmp( problem_type, 'LYAP' )
    fullspace_file_name = sprintf( ...
        '%s_Xref_full_lev_%d_lambda_%g.mat', ...
        problem_type, ...
        pars_ML.lev_finest, ...
        pars_problem.lambda );
else
    fullspace_file_name = sprintf( ...
        '%s_Xref_full_lev_%d.mat', ...
        problem_type, ...
        pars_ML.lev_finest );
end

fullspace_file_path = fullfile( ...
    reference_directory, fullspace_file_name );

ref_full.file_path = fullspace_file_path;

if ~exist( fullspace_file_path, 'file' )
    warning( ...
        [ 'Full-space reference file not found: %s. ' ...
         'Continuing with the rank-K reference only.' ], ...
        fullspace_file_path );
    return
end

loaded_data = load( fullspace_file_path );
if ~metadataMatches( loaded_data, problem_type, pars_problem, pars_ML, n_F )
    warning( 'Reference:Metadata', ...
        'Full-space reference metadata in %s does not match this problem. It will not be used.', ...
        fullspace_file_path );
    return
end

required_fields = { ...
    'X_ref_full', ...
    'F_ref_full', ...
    'norm_X_ref_full' };

for ifield = 1:numel( required_fields )
    if ~isfield( loaded_data, required_fields{ifield} )
        warning( ...
            [ 'Full-space reference file %s does not contain the ' ...
             'expected variables. It will not be used.' ], ...
            fullspace_file_path );
        return
    end
end

if ~isequal( size( loaded_data.X_ref_full ), [ n_F, n_F ] )
    warning( ...
        [ 'Full-space reference in %s has size %d x %d, but the ' ...
         'finest problem has size %d x %d. It will not be used.' ], ...
        fullspace_file_path, ...
        size( loaded_data.X_ref_full, 1 ), ...
        size( loaded_data.X_ref_full, 2 ), ...
        n_F, n_F );
    return
end

ref_full.X_ref_full = loaded_data.X_ref_full;
ref_full.F_ref_full = loaded_data.F_ref_full;
ref_full.norm_X_ref_full = loaded_data.norm_X_ref_full;

if isfield( loaded_data, 'gradnorm_ref_full' )
    ref_full.gradnorm_ref_full = loaded_data.gradnorm_ref_full;
end

is_loaded = true;

fprintf( '+--------------------------------------------------------------+\n' );
fprintf( '|              Loaded full-space reference                    |\n' );
fprintf( '+--------------------------------------------------------------+\n' );
fprintf( '| file: %s\n', ref_full.file_path );
fprintf( '| full-space reference value: %+.16e\n', ref_full.F_ref_full );

if isfinite( ref_full.gradnorm_ref_full )
    fprintf( '| full-space grad.norm: %.8e\n', ref_full.gradnorm_ref_full );
end

fprintf( '+--------------------------------------------------------------+\n' );

end

function [ matches ] = metadataMatches( data, problem_type, pars_problem, pars_ML, n_F )
% Older caches may omit metadata; when present, every declaration must agree.
matches = true;
sources = {data};
for name = {'reference_info', 'pars_problem'}
    if isfield( data, name{1} )
        if ~isstruct( data.( name{1} ) ) || ~isscalar( data.( name{1} ) )
            matches = false;
            return
        end
        sources{end+1} = data.( name{1} ); %#ok<AGROW>
    end
end
for j = 1:numel( sources )
    info = sources{j};
    if isfield( info, 'problem_type' )
        try
            same_type = strcmp( normalizeProblemType( info.problem_type ), problem_type );
        catch
            same_type = false;
        end
        if ~same_type
            matches = false;
            return;
        end
    end
    if ~strcmp( problem_type, 'LYAP' ) && isfield( info, 'lambda' ) && ...
            ~sameScalar( info.lambda, pars_problem.lambda )
        matches = false;
        return
    end
    if ( isfield( info, 'lev' ) && ~sameScalar( info.lev, pars_ML.lev_finest ) ) || ...
            ( isfield( info, 'n' ) && ~sameScalar( info.n, n_F ) )
        matches = false;
        return
    end
end
end

function [ same ] = sameScalar( actual, expected )
same = isnumeric( actual ) && isscalar( actual ) && isreal( actual ) && ...
    isfinite( actual ) && actual == expected;
end
