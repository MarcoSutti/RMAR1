function [ setup ] = prepareRMAR1RMGLSCase( ...
    pars_problem, pars_ML, pars_RMAR1, options_arc_ref_rankK )

% function [ setup ] = prepareRMAR1RMGLSCase( ...
%     pars_problem, pars_ML, pars_RMAR1, options_arc_ref_rankK )
% Purpose: Builds the common hierarchy, physical problems, and deterministic
%          initial point for RMAR1 and RMGLS comparisons.
% Created:     2026.09.13
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.13.

%   Builds the multilevel hierarchy and physical problems and creates the
%   common deterministic initial point. If a nonempty ARC options structure
%   is supplied as the fourth input, also computes the high-accuracy rank-K
%   reference solution for backward compatibility with comparison drivers.

pars_problem.problem_type = normalizeProblemType( pars_problem.problem_type );
if nargin < 4
    options_arc_ref_rankK = [ ];
end

hierarchy = buildRMAR1Hierarchy( pars_problem, pars_ML );
num_levels = numel( hierarchy );
idx_F = num_levels;
n_F = hierarchy( idx_F ).n;

if pars_RMAR1.verbosity >= 1
    fprintf( 'Multilevel hierarchy:\n' );
    for j = num_levels:-1:1
        fprintf( '  hierarchy(%d): level %d, n = %d\n', ...
            j, hierarchy( j ).lev, hierarchy( j ).n );
    end
end

% Precompute quantities shared by both methods.
sace_forcing = 'zero';
if isfield( pars_problem, 'sace_forcing' )
    sace_forcing = pars_problem.sace_forcing;
end
[ Gamma_h, Precomputed ] = precomputeAhGammahL( ...
    pars_ML, pars_problem.problem_type, pars_RMAR1.verbosity, sace_forcing );

% Define the physical problem on every level.
hierarchy = buildRMAR1Problems( ...
    hierarchy, pars_problem.problem_type, Gamma_h, Precomputed );

if pars_RMAR1.verbosity >= 1
    fprintf( 'Problems defined on hierarchy:\n' );
    for j = 1:num_levels
        fprintf( '  level %d: n = %d\n', ...
            hierarchy( j ).lev, hierarchy( j ).n );
    end
end

pb_F = hierarchy( idx_F ).problem;

% Common deterministic initial point. The caller controls the RNG state.
X0 = getInitialPoint( n_F, pars_problem.K );

setup.hierarchy = hierarchy;
setup.Gamma_h = Gamma_h;
setup.Precomputed = Precomputed;
setup.num_levels = num_levels;
setup.idx_F = idx_F;
setup.n_F = n_F;
setup.pb_F = pb_F;
setup.X0 = X0;

% Optional backward-compatible rank-K reference computation. Benchmark
% drivers should pass [] and load a precomputed reference only after all
% timed runs have completed.
if ~isempty( options_arc_ref_rankK )

    if pars_RMAR1.verbosity >= 1
        fprintf( '+--------------------------------------------------------------+\n' );
        fprintf( '|       Compute high-accuracy rank-K reference solution       |\n' );
        fprintf( '+--------------------------------------------------------------+\n' );
    end

    [ X_ref_rankK, F_ref_rankK, X_ref_rankK_mat, ...
        norm_X_ref_rankK ] = computeReferenceSolution( ...
            pb_F, X0, options_arc_ref_rankK );

    if pars_RMAR1.verbosity >= 1
        fprintf( 'Rank-K reference value: %.10e.\n', F_ref_rankK );
    end

    setup.X_ref_rankK = X_ref_rankK;
    setup.X_ref_rankK_mat = X_ref_rankK_mat;
    setup.F_ref_rankK = F_ref_rankK;
    setup.norm_X_ref_rankK = norm_X_ref_rankK;
end

end
