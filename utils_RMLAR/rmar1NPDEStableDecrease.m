function [ decrease, delta_norm ] = rmar1NPDEStableDecrease( problem, Ah, lambda, X, Y )

% function [ decrease, delta_norm ] = rmar1NPDEStableDecrease( problem, Ah, lambda, X, Y )
% Purpose: Computes the original cubic NPDE cost decrease and displacement
%          norm from stable thin-factor differences.
% Created:     Not recorded
% Last change: 2026.11.06

%   Nov 6, 2026:
%       Use a common cancellation-safe dense displacement on small grids.
%
%   Oct 27, 2026:
%       Contract the cubic remainder in untruncated Hadamard factors on
%       fine meshes and use a grouped two-rank stable displacement.
%
%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.
%
%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% f(X)-f(Y) is evaluated around X, avoiding subtraction of nearby costs.

k = size( X.S, 1 );
assert( isequal( size( X.S ), [ k k ] ) && isequal( size( Y.S ), [ k k ] ) && ...
    size( Ah, 1 )==size( X.U, 1 ) && size( Ah, 2 )==size( X.V, 1 ), ...
    'NPDEStableDecrease:Shape', 'Incompatible NPDE factors or operator.' );

% Small coarse models must use the same displacement as their coherent
% linear/quadratic terms, avoiding independent QR/SVD reconstruction errors.
if size( Ah, 1 ) <= 65
    delta = rmar1SmallGridDifference( X, Y );
    E = problem.egrad( X );
    gradient = E.U*( E.S*E.V' );
    area = 1/( size( X.U, 1 )-1 )^2;
    curvature = Ah*delta+delta*Ah+lambda*area*delta;
    Xmat = X.U*( X.S*X.V' );
    decrease = -sum( gradient.*delta, 'all' ) - ...
        0.5*sum( delta.*curvature, 'all' ) - ...
        lambda*area*sum( ( delta.*delta ).*( Xmat+delta/3 ), 'all' );
    delta_norm = norm( delta, 'fro' );
    assert( isfinite( decrease ) && isfinite( delta_norm ), ...
        'NPDEStableDecrease:Finite', 'Nonfinite NPDE decrease.' );
    return
end

% Y-X = (Uy-Ux)*Sy*Vy' + Ux*((Sy-Sx)*Vy' + Sx*(Vy-Vx)').
% Group the repeated Ux factor without dropping any part of the difference.
D.U = [ Y.U-X.U, X.U ];
D.S = speye( 2*k );
D.V = [ Y.V*Y.S', Y.V*( Y.S-X.S )' + ( Y.V-X.V )*X.S' ];
[ Qu, Ru ] = qr( D.U, 0 );
[ Qv, Rv ] = qr( D.V, 0 );
[ Uc, Sc, Vc ] = svd( Ru*Rv', 'econ' );
D.U = Qu*Uc;
D.S = Sc;
D.V = Qv*Vc;
delta_norm = norm( Sc, 'fro' );

E = problem.egrad( X );
H.U = [ Ah*D.U, D.U ];
H.S = blkdiag( D.S, D.S );
H.V = [ D.V, Ah*D.V ];
n = size( X.U, 1 );
area = 1/( n-1 )^2;
r = size( D.S, 1 );
if n > r*r
    % The exact cubic remainder is <X,D.^2> + <D,D.^2>/3. Absorb
    % the core before the Hadamard product, so its core stays sparse.
    D_power = struct( 'U', D.U*D.S, 'S', speye( r ), 'V', D.V );
    D_squared = getFactorizedHadamard( D_power, D_power );
    nonlinear_remainder = lambda*area * ...
        ( lowRankInner( X, D_squared ) + lowRankInner( D, D_squared )/3 );
else
    % On tiny coarse meshes a dense local remainder costs less than
    % constructing the squared factors; it evaluates the same polynomial.
    Dmat = D.U*D.S*D.V';
    Xmat = X.U*X.S*X.V';
    nonlinear_remainder = lambda*area*sum( ...
        ( Dmat.*Dmat ).*( Xmat+Dmat/3 ), 'all' );
end

decrease = -lowRankInner( E, D ) ...
    -0.5*lowRankInner( D, H ) ...
    -0.5*lambda*area*delta_norm^2 ...
    -nonlinear_remainder;
assert( isfinite( decrease ) && isfinite( delta_norm ), ...
    'NPDEStableDecrease:Finite', 'Nonfinite NPDE decrease.' );
end

function [ value ] = lowRankInner( A, B )
% Contract a Frobenius product without forming a square product for TRACE.
if size( A.S, 1 )>size( B.S, 1 )
    temporary = A;
    A = B;
    B = temporary;
end
left = A.S'*( A.U'*B.U );
right = B.S*( B.V'*A.V );
value = real( sum( left.*right.', 'all' ) );
end
