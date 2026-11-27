function [ gradient, step ] = rmar1OrthographicPullbackGradient( M, anchor, X, rgradient, step )

% function [ gradient, step ] = rmar1OrthographicPullbackGradient( M, anchor, X, rgradient, step )
% Purpose: Computes the fixed-anchor orthographic pullback gradient and
%          inverse-retraction step from the current Riemannian gradient.
% Created:     Not recorded
% Last change: 2026.11.12

%   Nov 12, 2026:
%       Reuse an inverse step already computed by a stopping check.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Fixed-rank embedded geometry, Frobenius metric, orthographic retraction.
% The returned vector belongs to T_anchor, not T_X.
% All products are thin; no ambient n-by-n matrix or explicit inverse is formed.

if nargin < 5
    step = M.inv_retr( anchor, X );
end
A = anchor.S + step.M;
assert( all( isfinite( A( : ) ) ) && rcond( A ) > 0, ...
    'CoarseStop:RetractionDomain', 'The orthographic core must be nonsingular.' );
ambient = M.tangent2ambient( X, rgradient );
GV = ambient.U * ( ambient.S * ( ambient.V' * anchor.V ) );
GC = ambient.U * ( ambient.S * ( ambient.V' * step.Vp ) );
GtU = ambient.V * ( ambient.S' * ( ambient.U' * anchor.U ) );
GtB = ambient.V * ( ambient.S' * ( ambient.U' * step.Up ) );
gradient.M = anchor.U' * GV - ( A' \ ( step.Up' * GC ) ) / A';
gradient.Up = GV + GC / A';
gradient.Up = gradient.Up - anchor.U * ( anchor.U' * gradient.Up );
gradient.Vp = GtU + GtB / A;
gradient.Vp = gradient.Vp - anchor.V * ( anchor.V' * gradient.Vp );
end
