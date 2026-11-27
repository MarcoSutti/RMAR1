function [ tolerance ] = rmar1CostResolution( a, b )

% function [ tolerance ] = rmar1CostResolution( a, b )
% Purpose: Estimates the floating-point resolution of a difference between
%          two objective values from their magnitude and machine precision.
% Created:     Not recorded
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Experimental resolution estimate, not a rigorous forward error bound.
% Relative tolerance: 16*machine_epsilon*cost_scale; no unit absolute floor.
% Cost-offset dependent, like any test based on the values being subtracted.

scale = max( abs( a ), abs( b ) );
if ~isfinite( a ) || ~isfinite( b )
    tolerance = Inf;
else
    tolerance = 16 * eps( class( scale ) ) * scale;
end
end
