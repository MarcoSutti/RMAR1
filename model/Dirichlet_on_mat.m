function [ Wh_mat ] = Dirichlet_on_mat( Wh_mat )

% function [ Wh_mat ] = Dirichlet_on_mat( Wh_mat )
% Purpose: Applies homogeneous Dirichlet boundary conditions to the matrix
%          Wh_mat.
% Created:     Not recorded
% Last change: 2026.10.24

Wh_mat( 1, : ) = 0;
Wh_mat( end, : ) = 0;
Wh_mat( 2:end-1, 1 ) = 0;
Wh_mat( 2:end-1, end ) = 0;

end
