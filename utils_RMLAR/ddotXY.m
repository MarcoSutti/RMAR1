function [ Z ] = ddotXY( X, Y )

% function [ Z ] = ddotXY( X, Y )
% Purpose: Computes the Frobenius inner product of X and Y using only their
%          interior entries.
% Created:     Not recorded
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 19.03.2019.

% product that excludes the boundaries. It takes into account only inner
% part of matrices X and Y.

Z = sum( sum( X( 2:end-1, 2:end-1 ).*Y( 2:end-1, 2:end-1 ) ) );

end