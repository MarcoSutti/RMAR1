function [ decrease, delta_norm, D ] = rmar1CoherentStableDecrease( ...
    problem_H, anchor, coefficient, lambda_k, X, Y )

% function [ decrease, delta_norm, D ] = rmar1CoherentStableDecrease( ...
%     problem_H, anchor, coefficient, lambda_k, X, Y )
% Purpose: Computes the cost decrease and displacement norm of a nested
%          coherent model using stable factorised differences.
% Created:     Not recorded
% Last change: 2026.11.12

%   Nov 12, 2026:
%       Reuse the parent callback's optional displacement output.
%
%   Nov 12, 2026:
%       Retain QR cores and reuse one projected trial displacement.
%
%   Nov 6, 2026:
%       Keep small-grid normal displacements quadratic in the factor changes.
%
%   Nov 3, 2026:
%       Use exact small-grid dense projectors and reuse anchor differences.
%

%   Oct 27, 2026:
%       Reuse the underlying displacement norm and group repeated factors
%       in exact two-rank differences, retaining stable QR/SVD evaluation.
%
%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.
%
%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

%   The coherent model at the fixed anchor A is
%     m(Z) = f_H(Z) + <C,Z-A> + lambda_k/2 * ||P_A(Z-A)||_F^2.
%   problem_H.stable_costdiff(X,Y) supplies f_H(X)-f_H(Y); it may itself
%   represent an earlier coherent model. All inner products below use
%   factored differences and never form an n-by-n matrix.
%
%   decrease = m(X)-m(Y), so a positive value means descent from X to Y.
%   Subtracting two separately evaluated costs can lose a small decrease
%   near convergence: rounding can make the costs equal or obscure the
%   sign. Acceptance ratios and strict-decrease checks need that sign.
%   Evaluate the parent decrease directly, then add the linear and
%   quadratic differences using D = Y-X. The quadratic identity below
%   avoids subtracting two nearly equal squared norms. QR keeps D
%   in a compact factored form; it does not remove all roundoff error.
%   When requested, delta_norm is the parent callback's ||Y-X||_F,
%   not the norm of an inverse-retraction step.

assert( isfield( problem_H, 'stable_costdiff' ) && ...
    isa( problem_H.stable_costdiff, 'function_handle' ), ...
    'StableCoherent:Parent', 'The underlying model needs stable_costdiff.' );
assert( isfinite( lambda_k ) && lambda_k>=0, ...
    'StableCoherent:Lambda', 'Regularization must be nonnegative.' );

% A replacement callback invalidates the old displacement-output capability.
shared_difference = isfield( problem_H, 'stable_costdiff_factors' ) && ...
    isequal( problem_H.stable_costdiff, problem_H.stable_costdiff_factors );
if shared_difference
    [ decrease, delta_norm, D ] = problem_H.stable_costdiff( X, Y );
elseif nargout > 1
    [ decrease, delta_norm ] = problem_H.stable_costdiff( X, Y );
else
    decrease = problem_H.stable_costdiff( X, Y );
end

% The underlying callback has already computed ||Y-X|| when requested.
% Retain a well-conditioned displacement for the linear/quadratic terms.
if size( X.U, 1 ) <= 65 && size( X.V, 1 ) <= 65
    % Small grids need no QR/SVD compression. Keep the same telescoping
    % displacement and evaluate the exact projector in ambient coordinates.
    if shared_difference
        delta = D.dense;
    else
        delta = denseDifference( X, Y );
    end
    C = coefficient.U*( coefficient.S*coefficient.V' );
    decrease = decrease - real( sum( conj( C ).*delta, 'all' ) );
    if lambda_k>0
        if isequal( anchor, X )
            projected_sum = denseProjection( anchor, delta );
        elseif isequal( anchor, Y )
            projected_sum = -denseProjection( anchor, delta );
        else
            projected_sum = denseProjection( anchor, denseDifference( anchor, X ) ) + ...
                denseProjection( anchor, denseDifference( anchor, Y ) );
        end
        decrease = decrease - ( lambda_k/2 ) * ...
            real( sum( conj( delta ).*projected_sum, 'all' ) );
    end
    assert( isfinite( decrease ), ...
        'StableCoherent:Finite', 'Nonfinite model decrease or displacement.' );
    if nargout > 1
        assert( isfinite( delta_norm ), ...
            'StableCoherent:Finite', 'Nonfinite model decrease or displacement.' );
    end
    if nargout > 2 && ~shared_difference
        D = struct( 'dense', delta );
    end
    return
end
if ~shared_difference
    D = differenceFactors( X, Y );
end
decrease = decrease - factoredInner( coefficient, D );

if lambda_k>0
    % P_A is an orthogonal projector. Consequently
    % ||P_A(X-A)||^2 - ||P_A(Y-A)||^2
    %     = -<Y-X,P_A(X-A)+P_A(Y-A)>.
    if isequal( anchor, X )
        % Here X-A is exactly zero and Y-A is the displacement already built.
        PY = projOntoTangentSpaceFactored( anchor, D );
        regularizer_difference = factoredInner( D, PY );
    elseif isequal( anchor, Y )
        PX = projOntoTangentSpaceFactored( anchor, D );
        regularizer_difference = -factoredInner( D, PX );
    else
        % Self-adjointness lets both pairings share the projection of D.
        PD = projOntoTangentSpaceFactored( anchor, D );
        DX = differenceFactors( anchor, X );
        DY = differenceFactors( anchor, Y );
        regularizer_difference = factoredInner( PD, DX )+factoredInner( PD, DY );
    end
    decrease = decrease - ( lambda_k/2 ) * regularizer_difference;
end
assert( isfinite( decrease ), ...
    'StableCoherent:Finite', 'Nonfinite model decrease or displacement.' );
if nargout > 1
    assert( isfinite( delta_norm ), ...
        'StableCoherent:Finite', 'Nonfinite model decrease or displacement.' );
end
end

function [ delta ] = denseDifference( X, Y )
delta = rmar1SmallGridDifference( X, Y );
end

function [ projected ] = denseProjection( anchor, delta )
left = anchor.U'*delta;
right = delta*anchor.V;
projected = anchor.U*left + right*anchor.V' - ...
    anchor.U*( left*anchor.V )*anchor.V';
end

function [ D ] = differenceFactors( X, Y )
k = size( X.S, 1 );
assert( isequal( size( X.S ), [ k, k ] ) && isequal( size( Y.S ), [ k, k ] ) && ...
    size( X.U, 1 )==size( Y.U, 1 ) && size( X.V, 1 )==size( Y.V, 1 ), ...
    'StableCoherent:Shape', 'Incompatible factored points.' );
% Group the repeated X.U factor without subtracting full ambient points.
D.U = [ Y.U-X.U, X.U ];
D.V = [ Y.V*Y.S', Y.V*( Y.S-X.S )' + ( Y.V-X.V )*X.S' ];
[ Qu, Ru ] = qr( D.U, 0 );
[ Qv, Rv ] = qr( D.V, 0 );
% The orthonormal QR bases and their small core already represent D.
D.U = Qu;
D.S = Ru*Rv';
D.V = Qv;
end

function [ value ] = factoredInner( A, B )
left = A.S'*( A.U'*B.U );
right = B.S*( B.V'*A.V );
value = real( sum( left.*right.', 'all' ) );
end
