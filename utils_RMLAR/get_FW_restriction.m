function [ R_FW ] = get_FW_restriction( m )

% function [ R_FW ] = get_FW_restriction( m )
% Purpose: Constructs the full-weighting restriction matrix from a fine grid
%          with m points to its next coarser grid.
% Reference: Hackbusch (1985), p. 22, equation (2.3.7b).
% Created:     Not recorded
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.08.31.

    % Number of coarse-grid points

    M = ( m-1 )/2 + 1;

    R_FW = sparse( M, m );

    % Homogeneous Dirichlet boundary:
    % first and last coarse rows remain identically zero.

    for i = 2:M-1

        j = 2*i - 1;

        R_FW( i, j-1 ) = 1/4;
        R_FW( i, j ) = 1/2;
        R_FW( i, j+1 ) = 1/4;

    end

end
