function [ X0, initialization ] = rmar1CoarseInitialization( hierarchy, K, options, seed, use_sine_start )

% function [ X0, initialization ] = rmar1CoarseInitialization( hierarchy, K, options, seed, use_sine_start )
% Purpose: Solves the physical problem on the coarsest grid and prolongs its
%          rank-K factors to initialize the finest grid.
% Created:     2026.10.30
% Last change: 2026.11.23

% Physical coarse solve with editable options; prolong only thin factors.
saved_rng = rng;
restore_rng = onCleanup( @( ) rng( saved_rng ) );
timer = tic;
rng( seed );
problem = hierarchy( 1 ).problem;
if nargin < 5
    use_sine_start = strcmp( hierarchy( 1 ).pars.problem_type, 'SACE' );
end
if use_sine_start
    X = getAllenCahnInitialPoint( hierarchy( 1 ).n, K );
else
    X = getInitialPoint( hierarchy( 1 ).n, K );
end
allow_unconverged = isfield( options, 'allow_unconverged' ) && options.allow_unconverged;
validateattributes( allow_unconverged, {'logical'}, {'scalar'} );
arc_options = options;
if isfield( arc_options, 'allow_unconverged' )
    arc_options = rmfield( arc_options, 'allow_unconverged' );
end
[ X, ~, info ] = arc_modified( problem, X, arc_options );
X = coarseStartFactors( X.U, X.S, X.V, K );
g = problem.rgrad( X );
initialization.coarse_gradnorm = problem.M.norm( X, g );
initialization.coarse_cost = problem.cost( X );
initialization.options = options;
initialization.arc_info = info;
initialization.seed = seed;
initialization.coarse_level = hierarchy( 1 ).lev;
initialization.method = 'coarse physical solve followed by prolongation only';
initialization.converged = initialization.coarse_gradnorm<=options.tolgradnorm;
initialization.accepted_unconverged = ~initialization.converged && allow_unconverged;
assert( isfinite( initialization.coarse_gradnorm ) && ...
    ( initialization.converged || allow_unconverged ), ...
    'ConvergenceBehavior:CoarseStart', 'Coarse initialization gradient %.8e exceeds the target %.8e.', ...
    initialization.coarse_gradnorm, options.tolgradnorm );
if initialization.accepted_unconverged
    fprintf( 'Using stopped coarse initialization iterate: gradient %.8e, target %.8e.\n', ...
        initialization.coarse_gradnorm, options.tolgradnorm );
end
for level = 2:numel( hierarchy )
    P = hierarchy( level ).P_FW;
    X = coarseStartFactors( P*X.U, X.S, P*X.V, K );
end
X0 = X;
initialization.seconds = toc( timer );
initialization.X0 = X0;
end

function [ X ] = coarseStartFactors( U, S, V, K )

% function [ X ] = coarseStartFactors( U, S, V, K )
% Purpose: Enforces zero boundary rows and restores orthonormal rank-K factors
%          using thin QR factorizations and a small SVD.
% Created:     Not recorded
% Last change: 2026.11.23

U( [ 1 end ], : ) = 0;
V( [ 1 end ], : ) = 0;
[ Qu, Ru ] = qr( U, 0 );
[ Qv, Rv ] = qr( V, 0 );
[ Uc, Sc, Vc ] = svd( Ru*S*Rv', 'econ' );
s = diag( Sc );
assert( all( isfinite( s ) ) && numel( s )==K && s( end )>100*eps*s( 1 ), ...
    'ConvergenceBehavior:RankLoss', 'Coarse initialization lost numerical rank.' );
X.U = Qu*Uc;
X.S = Sc;
X.V = Qv*Vc;
X.U( [ 1 end ], : ) = 0;
X.V( [ 1 end ], : ) = 0;
assert( norm( X.U'*X.U-eye( K ), 'fro' )<1e-10 && ...
    norm( X.V'*X.V-eye( K ), 'fro' )<1e-10, ...
    'ConvergenceBehavior:Orthogonality', 'Nonorthogonal initial factors.' );
end

