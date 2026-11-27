function [ inside, score, details ] = rmar1OrthographicLocalDomain( M, anchor, X, relative_radius )

% function [ inside, score, details ] = rmar1OrthographicLocalDomain( M, anchor, X, relative_radius )
% Purpose: Checks whether a point belongs to the prescribed fixed-anchor
%          orthographic chart using thin-factor and small-core products.
% Created:     Not recorded
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% For s=R_anchor^{-1}(X), the four relative block norms bound the core
% perturbation from both sides and the two transverse blocks. A finite
% relative_radius must lie in (0,1); Inf disables the membership bound.
% Every product uses small cores and thin factors, with no explicit inverse.

assert( isnumeric( relative_radius ) && isreal( relative_radius ) && ...
    isscalar( relative_radius ) && ( relative_radius == Inf || ...
    ( isfinite( relative_radius ) && relative_radius > 0 && relative_radius < 1 ) ), ...
    'CoarseStop:LocalDomain', 'chart_relative_radius must lie in (0,1), or be Inf.' );
assert( all( isfinite( anchor.S( : ) ) ) && size( anchor.S, 1 ) == size( anchor.S, 2 ) && ...
    rcond( anchor.S ) > 0, 'CoarseStop:RetractionDomain', ...
    'The fixed anchor core must be finite and nonsingular.' );

step = M.inv_retr( anchor, X );
block_scores = Inf( 1, 4 );
if all( isfinite( [ step.M( : ); step.Up( : ); step.Vp( : ) ] ) )
    blocks = {step.M / anchor.S, anchor.S \ step.M, ...
        step.Up / anchor.S, step.Vp / anchor.S'};
    for j = 1:numel( blocks )
        if all( isfinite( blocks{j}( : ) ) )
            block_scores( j ) = norm( blocks{j}, 2 );
        end
    end
end
score = max( block_scores );
inside = isfinite( score ) && score <= relative_radius;
if nargout > 2
    details = struct( 'relative_radius', relative_radius, ...
        'core_right_score', block_scores( 1 ), 'core_left_score', block_scores( 2 ), ...
        'up_score', block_scores( 3 ), 'vp_score', block_scores( 4 ) );
end
end
