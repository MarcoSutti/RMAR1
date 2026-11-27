function [ hierarchy ] = buildRMAR1Hierarchy( pars_problem, pars_ML )

% function [ hierarchy ] = buildRMAR1Hierarchy( pars_problem, pars_ML )
% Purpose: Builds the fixed-rank manifolds, level parameters, and restriction
%          and prolongation operators of the RMAR1 hierarchy.
% Created:     Not recorded
% Last change: 2026.11.13

%   Oct 26, 2026:
%       Enforce the project's four-argument modified manifold factory.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.11.

% Build the multilevel hierarchy used by RMAR1.
%
% For every level, the function constructs the fixed-rank manifold and
% stores the parameters associated with that level. For every non-coarsest
% level, it also constructs the restriction and prolongation operators
% connecting it to the next coarser level.
%
% The hierarchy is ordered from coarse to fine:
%
%   hierarchy(1)   : coarsest level
%   hierarchy(end) : finest level
%
% Input:
%   pars_problem : problem/manifold parameters used on each level
%   pars_ML      : multilevel hierarchy and transfer-operator parameters
%
% Output:
%   hierarchy : multilevel hierarchy

pars_problem.problem_type = normalizeProblemType( pars_problem.problem_type );
root = fileparts( fileparts( mfilename( 'fullpath' ) ) );
assert( strcmpi( which( 'fixedrankembeddedfactory_modified' ), ...
    fullfile( root, 'manopt_adapters', 'fixedrankembeddedfactory_modified.m' ) ) && ...
    nargin( 'fixedrankembeddedfactory_modified' ) == 4, ...
    'RMLAR:ModifiedFactoryPath', 'Use manopt_adapters/fixedrankembeddedfactory_modified.m.' );
num_levels = pars_ML.lev_finest - pars_ML.lev_coarsest + 1;

hierarchy = struct( [ ] );

%--------------------------------------------------------------------------
% Build levels and manifolds.
%--------------------------------------------------------------------------
for j = 1:num_levels

    lev_j = pars_ML.lev_coarsest + j - 1;
    n_j = 2^lev_j + 1;

    hierarchy( j ).lev = lev_j;
    hierarchy( j ).n = n_j;

    % Parameters associated with this level.
    % lev_coarsest is retained as level-indexing metadata because the
    % discretized problem routines use it to locate Gamma_h and Precomputed.
    hierarchy( j ).pars = pars_problem;
    hierarchy( j ).pars.lev = lev_j;
    hierarchy( j ).pars.lev_coarsest = pars_ML.lev_coarsest;

    % Fixed-rank manifold on this level.
    hierarchy( j ).M = fixedrankembeddedfactory_modified( n_j, n_j, pars_problem.K, pars_problem.retr_type );

end

%--------------------------------------------------------------------------
% The coarsest level has no lower level.
%--------------------------------------------------------------------------
hierarchy( 1 ).R_Inj = [ ];
hierarchy( 1 ).R_FW = [ ];
hierarchy( 1 ).P_FW = [ ];

%--------------------------------------------------------------------------
% Build transfer operators between consecutive levels.
%
% hierarchy(j).R_Inj : point restriction
% hierarchy(j).R_FW  : full-weighting stencil; ambient gradients use P_FW' on both sides
% hierarchy(j).P_FW  : spatial prolongation before tangent projection
%--------------------------------------------------------------------------
for j = 2:num_levels

    n_fine = hierarchy( j ).n;
    n_coarse = hierarchy( j-1 ).n;

    hierarchy( j ).R_Inj = getInjectionMatrix( n_fine );

    hierarchy( j ).R_FW = get_FW_restriction( n_fine );

    hierarchy( j ).P_FW = ( 1/pars_ML.sigma ) * hierarchy( j ).R_FW';

    % Consistency checks.
    assert( isequal( ...
        size( hierarchy( j ).R_Inj ), ...
        [ n_coarse, n_fine ] ) );

    assert( isequal( ...
        size( hierarchy( j ).R_FW ), ...
        [ n_coarse, n_fine ] ) );

    assert( isequal( ...
        size( hierarchy( j ).P_FW ), ...
        [ n_fine, n_coarse ] ) );

end

end
