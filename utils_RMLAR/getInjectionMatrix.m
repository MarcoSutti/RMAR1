function [ R_Inj ] = getInjectionMatrix( m )

% function [ R_Inj ] = getInjectionMatrix( m )
% Purpose: Constructs the injection restriction matrix between two
%          consecutive grid levels.
% Created:     07.01.2019
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble in the RMLAR documentation style.
%       Previous last-change date recorded in this file: 20.02.2019.

% Computes the injection restriction matrix.

% Number of points in the coarser grid

M = ( m-1 )/2 + 1;

% Construct restriction operator 
R_Inj = sparse( M, m );

% Map each coarse-grid point to its coincident fine-grid point.
for i = 1:M
    R_Inj( i, 2*i-1 ) = 1;
end

end
