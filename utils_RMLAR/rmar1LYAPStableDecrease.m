function [ decrease, delta_norm, D ] = rmar1LYAPStableDecrease( problem, Ah, X, Y )

% function [ decrease, delta_norm, D ] = rmar1LYAPStableDecrease( problem, Ah, X, Y )
% Purpose: Computes the physical LYAP cost decrease and displacement norm
%          from thin-factor differences without subtracting nearby costs.
% Created:     Not recorded
% Last change: 2026.11.12

%   Nov 12, 2026:
%       Optionally return the displacement for coherent-model reuse.
%
%   Nov 12, 2026:
%       Use at most 2k columns and form the Hessian pairing in the core.
%
%   Nov 12, 2026:
%       Retain the QR core without a redundant SVD or basis rotations.
%
%   Nov 6, 2026:
%       Keep small-grid normal displacements quadratic in the factor changes.
%
%   Nov 3, 2026:
%       Use cancellation-safe dense differences on small physical grids.
%

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

%   decrease = f(X)-f(Y), without subtracting the two nearly equal costs.
%   Intended only for the physical LYAP objective, not the coarse model.
%   Problem.egrad(X) represents the ambient gradient in low-rank form;
%   the Hessian action on D=Y-X is Ah*D+D*Ah.

k = size( X.S, 1 );
assert( isequal( size( X.S ), [ k k ] ) && isequal( size( Y.S ), [ k k ] ) && ...
    size( Ah, 1 )==size( X.U, 1 ) && size( Ah, 2 )==size( X.V, 1 ), ...
    'StableDecrease:Shape', 'Incompatible LYAP factors or operator.' );

% Small physical grids are cheaper in dense form. The telescoping identity
% retains factor differences, including decreases far below the cost scale.
if size( Ah, 1 ) <= 65
    delta = rmar1SmallGridDifference( X, Y );
    E = problem.egrad( X );
    gradient = E.U*( E.S*E.V' );
    curvature = Ah*delta+delta*Ah;
    decrease = -sum( gradient.*delta, 'all' ) - ...
        0.5*sum( delta.*curvature, 'all' );
    delta_norm = norm( delta, 'fro' );
    if nargout > 2
        D = struct( 'dense', delta );
    end
    assert( isfinite( decrease ) && isfinite( delta_norm ), ...
        'StableDecrease:Finite', 'Nonfinite quadratic decrease.' );
    return
end

% Telescoping identity for the ambient matrix difference, retaining small
% differences of consecutive factors instead of subtracting full costs:
%   Y-X = (Uy-Ux)*Sy*Vy' + Ux*(Sy-Sx)*Vy' + Ux*Sx*(Vy-Vx)'.
% Group the repeated X.U factor before compression.
D.U = [ Y.U-X.U, X.U ];
D.V = [ Y.V*Y.S', Y.V*( Y.S-X.S )' + ( Y.V-X.V )*X.S' ];
% Compress the difference using only matrices with at most 2k columns.
% In particular, its norm must not be found by cancelling large Gram terms.
[ Qu, Ru ] = qr( D.U, 0 );
[ Qv, Rv ] = qr( D.V, 0 );
% The QR bases are orthonormal, so the small core already gives the norm.
% Keep that core instead of taking an SVD and rotating both thin bases.
D.U = Qu;
D.S = Ru*Rv';
D.V = Qv;
delta_norm = norm( D.S, 'fro' );

E = problem.egrad( X );
% Contract the Hessian action in the core, retaining both QR Gram matrices.
% This avoids doubled thin factors and a block-diagonal Hessian core.
AU = Ah*D.U;
AV = Ah*D.V;
hessian_core = ( D.U'*AU )*( D.S*( D.V'*D.V ) ) + ...
    ( D.U'*D.U )*( D.S*( AV'*D.V ) );
quadratic = real( sum( conj( D.S ).*hessian_core, 'all' ) );
decrease = -lowRankInner( E, D )-0.5*quadratic;
assert( isfinite( decrease ) && isfinite( delta_norm ), ...
    'StableDecrease:Finite', 'Nonfinite quadratic decrease.' );
end

function [ value ] = lowRankInner( A, B )
% Frobenius inner product of U*S*V' factors, with no dense n-by-n matrix.
value = real( trace( ( A.U'*B.U )*B.S*( B.V'*A.V )*A.S' ) );
end
