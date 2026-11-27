function [ decrease, delta_norm ] = rmar1AllenCahnStableDecrease( problem, Ah, epsilon, X, Y )

% function [ decrease, delta_norm ] = rmar1AllenCahnStableDecrease( problem, Ah, epsilon, X, Y )
% Purpose: Computes the stationary Allen-Cahn cost decrease and displacement
%          norm from thin-factor differences without forming a dense iterate.
% Created:     2026.11.04
% Last change: 2026.11.04

%   Returns f(X)-f(Y) and ||Y-X||_F for zero-Dirichlet iterates. Taylor terms
%   around X retain small factor changes; no dense mesh-sized square matrix
%   is formed. The potential is -X.^2/2+X.^4/4; epsilon scales diffusion.

k = size( X.S, 1 );
assert( isequal( size( X.S ), [ k k ] ) && isequal( size( Y.S ), [ k k ] ) && ...
    size( Ah, 1 )==size( X.U, 1 ) && size( Ah, 2 )==size( X.V, 1 ), ...
    'AllenCahnStableDecrease:Shape', 'Incompatible Allen-Cahn factors or operator.' );

% Y-X = (Uy-Ux)*Sy*Vy' + Ux*((Sy-Sx)*Vy' + Sx*(Vy-Vx)').
% Group the repeated Ux factor to use only 2k columns while preserving the
% small differences of each factor, instead of subtracting the full costs.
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
area = 1/( size( X.U, 1 )-1 )^2;

% Absorb the cores before Hadamard products, keeping their cores sparse.
X_power = struct( 'U', X.U*X.S, 'S', speye( k ), 'V', X.V );
D_power = struct( 'U', D.U*D.S, 'S', speye( size( D.S, 2 ) ), 'V', D.V );
A = getFactorizedHadamard( X_power, D_power );  % X.*D
B = getFactorizedHadamard( D_power, D_power );  % D.^2
C.U = [ 2*A.U, B.U ];
C.S = speye( size( C.U, 2 ) );
C.V = [ A.V, B.V ];
% 1.5*sum(X.^2.*D.^2)+sum(X.*D.^3)+.25*sum(D.^4)
% = .5*||X.*D||_F^2 + .25*||2*X.*D+D.^2||_F^2.
% This nonnegative form also avoids cancellation inside the remainder.
nonlinear_remainder = area * ...
    ( 0.5*factoredNormSquared( A ) + 0.25*factoredNormSquared( C ) );
decrease = -lowRankInner( E, D ) - 0.5*epsilon*lowRankInner( D, H ) ...
    + 0.5*area*delta_norm^2 - nonlinear_remainder;
assert( isfinite( decrease ) && isfinite( delta_norm ), ...
    'AllenCahnStableDecrease:Finite', 'Nonfinite Allen-Cahn decrease.' );
end

function [ value ] = factoredNormSquared( A )
% Economy QR computes the norm without cancelling squared Gram terms.
[ ~, Ru ] = qr( A.U, 0 );
[ ~, Rv ] = qr( A.V, 0 );
value = norm( Ru*A.S*Rv', 'fro' )^2;
end

function [ value ] = lowRankInner( A, B )
% Contract through the smaller rank, avoiding a dense cubic-rank square core.
if size( A.S, 1 )>size( B.S, 1 )
    temporary = A;
    A = B;
    B = temporary;
end
value = real( trace( A.S'*( A.U'*B.U )*( B.S*( B.V'*A.V ) ) ) );
end
