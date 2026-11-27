function [ Z ] = X_plus_Y( X, Y, alpha )

% function [ Z ] = X_plus_Y( X, Y, alpha )
% Purpose: Computes X + alpha*Y on the matrix interior while excluding the
%          boundary entries.
% Created:     Not recorded
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 21.03.2019.

% The boundary entries of Z are zero.

Z = zeros( size( X ) );
if alpha ~= 1 && alpha ~= -1
    Z( 2:end-1, 2:end-1 ) = X( 2:end-1, 2:end-1 ) + alpha*Y( 2:end-1, 2:end-1 );
elseif alpha == 1
    Z( 2:end-1, 2:end-1 ) = X( 2:end-1, 2:end-1 ) + Y( 2:end-1, 2:end-1 );
elseif alpha == -1
    Z( 2:end-1, 2:end-1 ) = X( 2:end-1, 2:end-1 ) - Y( 2:end-1, 2:end-1 );
end

end