function [ Gamma ] = RHS_SACE_struct( h )

% function [ Gamma ] = RHS_SACE_struct( h )
% Purpose: Computes the zero forcing of the stationary Allen-Cahn model in
%          factorised format on the unit square.
% Created:     2026.11.04
% Last change: 2026.11.04

%   Empty-column factors represent an n-by-n zero matrix exactly, without
%   storing any nonzero forcing modes or allocating a dense square matrix.

n = round( 1/h ) + 1;
Gamma.U = zeros( n, 0 );
Gamma.S = zeros( 0, 0 );
Gamma.V = zeros( n, 0 );
end
