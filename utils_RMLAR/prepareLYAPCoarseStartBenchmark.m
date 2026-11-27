function [ X0, initialization ] = prepareLYAPCoarseStartBenchmark( hierarchy, K, initialization_seed, initialization_options, initialization_solver )

% function [ X0, initialization ] = prepareLYAPCoarseStartBenchmark( hierarchy, K, initialization_seed, initialization_options, initialization_solver )
% Purpose: Computes a physical coarse-grid solution and prolongs it to obtain
%          the common rank-K initial point for LYAP or NPDE benchmarks.
%          Optional seed and solver options retain the historical ARC defaults.
% Created:     Not recorded
% Last change: 2026.11.01

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Legacy name; the physical coarse solve also supports NPDE hierarchies.
% 2026.09.18. Original physical coarse solve, followed by prolongation only.
% The initial point is independent of fine-grid reference solutions.

if nargin < 3
    initialization_seed = 1;
end
if nargin < 4
    initialization_options = struct( );
end
if nargin < 5
    initialization_solver = 'ARC';
end
assert( ( ( ischar( initialization_solver ) && isrow( initialization_solver ) ) || ...
    ( isstring( initialization_solver ) && isscalar( initialization_solver ) ) ) && ...
    any( strcmp( initialization_solver, {'ARC', 'RAR1'} ) ), ...
    'Benchmark:CoarseStartSolver', 'Choose ARC or RAR1 for the physical coarse solve.' );
num_levels = numel( hierarchy );
saved_rng = rng;
restore_rng = onCleanup( @( ) rng( saved_rng ) );
start_clock = tic;
start_rng = rng;
rng( initialization_seed );
start_options.maxiter = 100;
start_options.tolgradnorm = 1e-8;
start_options.verbosity = 0;
start_options = mergeOptions( start_options, initialization_options );
start_problem = hierarchy( 1 ).problem;
start_X = getInitialPoint( hierarchy( 1 ).n, K );
if strcmp( initialization_solver, 'RAR1' )
    [ start_X, ~, start_info, start_options ] = rmar1RAR1( start_problem, start_X, start_options );
else
    [ start_X, ~, start_info ] = arc_modified( start_problem, start_X, start_options );
end
% Enforce Dirichlet conditions, then restore an orthonormal SVD representation.
start_X = coarseStartFactors( start_X.U, start_X.S, start_X.V, K );
start_g = start_problem.rgrad( start_X );
initialization.coarse_gradnorm = start_problem.M.norm( start_X, start_g );
initialization.coarse_cost = start_problem.cost( start_X );
initialization.options = start_options;
if strcmp( initialization_solver, 'RAR1' )
    initialization.solver = 'RAR1';
    initialization.rar1_info = start_info;
else
    initialization.arc_info = start_info;
end
initialization.seed = initialization_seed;
initialization.coarse_level = hierarchy( 1 ).lev;
initialization.method = 'coarse physical solve followed by prolongation only';
for start_level = 2:num_levels
    start_P = hierarchy( start_level ).P_FW;
    start_X = coarseStartFactors( start_P*start_X.U, start_X.S, ...
        start_P*start_X.V, K );
end
rng( start_rng );
X0 = start_X;
initialization.seconds = toc( start_clock );
initialization.X0 = X0;
assert( initialization.coarse_gradnorm <= start_options.tolgradnorm, ...
    'Benchmark:CoarseStart', 'Coarse initialization did not reach its target.' );
end

function [ X ] = coarseStartFactors( U, S, V, K )
% Only thin factors and K-by-K matrices are used; no dense n-by-n point.
U( [ 1 end ], : ) = 0;
V( [ 1 end ], : ) = 0;
[ Qu, Ru ] = qr( U, 0 );
[ Qv, Rv ] = qr( V, 0 );
[ Uc, Sc, Vc ] = svd( Ru*S*Rv', 'econ' );
singular_values = diag( Sc );
assert( all( isfinite( singular_values ) ) && numel( singular_values )==K && ...
    singular_values( end )>100*eps*singular_values( 1 ), ...
    'Coarse initialization lost numerical rank.' );
X.U = Qu*Uc;
X.S = Sc;
X.V = Qv*Vc;
X.U( [ 1 end ], : ) = 0;
X.V( [ 1 end ], : ) = 0;
assert( norm( X.U'*X.U-eye( K ), 'fro' )<1e-10 && ...
    norm( X.V'*X.V-eye( K ), 'fro' )<1e-10, 'Nonorthogonal initial factors.' );
end
