function [ Y, info ] = rmar1NormalGradientEnrichment( problem, X, new_rank, options )

% function [ Y, info ] = rmar1NormalGradientEnrichment( problem, X, new_rank, options )
% Purpose: Increases rank along leading normal-gradient singular directions,
%          accepting a step only after a stable Armijo decrease test.
% Created:     2026.11.02
% Last change: 2026.11.02
%
% Requires physical egrad and stable_costdiff callbacks. No reference solution
% is used. All gradient projections and decompositions use thin factors.
% X and Y satisfy homogeneous Dirichlet boundary conditions.
% Options: initial_step=1, backtrack_factor=0.5, armijo=1e-4,
%          max_backtracks=50 (in addition to the initial trial).

if nargin < 4 || isempty( options )
    options = struct( );
end
assert( isstruct( options ) && isscalar( options ), ...
    'NormalGradient:Options', 'Supply a scalar options struct.' );
options = setDefault( options, 'initial_step', 1 );
options = setDefault( options, 'backtrack_factor', 0.5 );
options = setDefault( options, 'armijo', 1e-4 );
options = setDefault( options, 'max_backtracks', 50 );
validateattributes( options.initial_step, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( options.backtrack_factor, {'numeric'}, {'scalar', 'real', 'finite', '>', 0, '<', 1} );
validateattributes( options.armijo, {'numeric'}, {'scalar', 'real', 'finite', '>', 0, '<', 1} );
validateattributes( options.max_backtracks, {'numeric'}, {'scalar', 'integer', 'nonnegative'} );
old_rank = size( X.S, 1 );
n = size( X.U, 1 );
m = size( X.V, 1 );
validateattributes( new_rank, {'numeric'}, ...
    {'scalar', 'integer', '>', old_rank, '<=', min( n, m )-2} );
assert( isequal( size( X.S ), [ old_rank old_rank ] ) && ...
    size( X.U, 2 )==old_rank && size( X.V, 2 )==old_rank && ...
    norm( X.U'*X.U-eye( old_rank ), 'fro' )<1e-10 && ...
    norm( X.V'*X.V-eye( old_rank ), 'fro' )<1e-10 && ...
    norm( X.U( [ 1 end ], : ), 'fro' )==0 && ...
    norm( X.V( [ 1 end ], : ), 'fro' )==0, ...
    'NormalGradient:Factors', 'Supply orthonormal zero-Dirichlet factors.' );
assert( isfield( problem, 'egrad' ) && isfield( problem, 'stable_costdiff' ), ...
    'NormalGradient:Callbacks', 'Supply physical gradient and stable decrease callbacks.' );
clock = tic;
E = problem.egrad( X );
% G_perp = (I-U*U')*E*(I-V*V'), represented without dense projectors.
A = E.U-X.U*( X.U'*E.U );
B = E.V-X.V*( X.V'*E.V );
A = A-X.U*( X.U'*A );
B = B-X.V*( X.V'*B );
A( [ 1 end ], : ) = 0;
B( [ 1 end ], : ) = 0;
[ Qa, Ra ] = qr( A, 0 );
[ Qb, Rb ] = qr( B, 0 );
[ L, S, R ] = svd( Ra*E.S*Rb', 'econ' );
singular_values = diag( S );
added = new_rank-old_rank;
assert( numel( singular_values )>=added && ...
    all( isfinite( singular_values ) ) && ...
    singular_values( added )>100*eps*singular_values( 1 ), ...
    'NormalGradient:InsufficientRank', ...
    'The normal gradient does not supply %d independent directions.', added );
P = Qa*L( :, 1:added );
Q = Qb*R( :, 1:added );
% Remove roundoff components in the existing spaces and at the boundary.
P = P-X.U*( X.U'*P );
Q = Q-X.V*( X.V'*Q );
P( [ 1 end ], : ) = 0;
Q( [ 1 end ], : ) = 0;
[ P, Rp ] = qr( P, 0 );
[ Q, Rq ] = qr( Q, 0 );
[ L, S, R ] = svd( Rp*S( 1:added, 1:added )*Rq', 'econ' );
P = P*L;
Q = Q*R;
% Put the negative sign in the new left factors so the new core is positive.
Y.U = [ X.U, -P ];
Y.V = [ X.V, Q ];
Y.U( [ 1 end ], : ) = 0;
Y.V( [ 1 end ], : ) = 0;
assert( norm( Y.U'*Y.U-eye( new_rank ), 'fro' )<1e-10 && ...
    norm( Y.V'*Y.V-eye( new_rank ), 'fro' )<1e-10, ...
    'NormalGradient:Orthogonality', 'Enriched factors are not orthonormal.' );
% The zero-padded anchor represents exactly X at the enlarged factor size.
anchor = Y;
anchor.S = blkdiag( X.S, zeros( added ) );
D = struct( 'U', -P, 'S', S, 'V', Q );
slope = real( trace( ( E.U'*D.U )*D.S*( D.V'*E.V )*E.S' ) );
assert( isfinite( slope ) && slope<0, ...
    'NormalGradient:Descent', 'The normal-gradient direction is not a descent direction.' );
alpha = options.initial_step;
accepted = false;
for backtracks = 0:options.max_backtracks
    Y.S = blkdiag( X.S, alpha*S );
    [ decrease, step_norm ] = problem.stable_costdiff( anchor, Y );
    if isfinite( decrease ) && decrease>0 && ...
            decrease>=-options.armijo*alpha*slope
        accepted = true;
        break
    end
    alpha = options.backtrack_factor*alpha;
end
assert( accepted, 'NormalGradient:LineSearch', ...
    'No Armijo step accepted after %d backtracks.', options.max_backtracks );
assert( all( isfinite( Y.S( : ) ) ) && ...
    min( svd( Y.S ) )>0, 'NormalGradient:Rank', 'Enrichment lost the requested rank.' );
info.method = 'rank continuation plus normal-gradient enrichment';
info.from_rank = old_rank;
info.to_rank = new_rank;
info.options = options;
info.normal_singular_values = singular_values;
info.selected_singular_values = diag( S );
info.directional_derivative = slope;
info.step_size = alpha;
info.backtracks = backtracks;
info.cost_decrease = decrease;
info.armijo_required_decrease = -options.armijo*alpha*slope;
info.step_norm = step_norm;
info.reference_used = false;
info.seconds = toc( clock );
end

function [ options ] = setDefault( options, name, value )
if ~isfield( options, name ) || isempty( options.( name ) )
    options.( name ) = value;
end
end
