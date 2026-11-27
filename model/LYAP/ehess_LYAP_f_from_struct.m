function [ EH ] = ehess_LYAP_f_from_struct( X, H, pars, Precomputed )

% function [ EH ] = ehess_LYAP_f_from_struct( X, H, pars, Precomputed )
% Purpose: Computes the Euclidean Hessian in factorized format.
% Created:     10.03.2020
% Last change: 2026.10.24

%--------------------------------------------------------------------------
idx = pars.lev - pars.lev_coarsest + 1;
%--------------------------------------------------------------------------

X = Dirichlet_on_struct( X );

% Convert the tangent direction H to factored ambient coordinates.
H_amb.U = [ X.U*H.M + H.Up, X.U ];
k_h = size( H_amb.U, 2 );
H_amb.S = speye( k_h );
H_amb.V = [ X.V, H.Vp ];

% Ensure the direction H respects homogeneous Dirichlet conditions
H_amb = Dirichlet_on_struct( H_amb );

%--------------------------------------------------------------------------
% Load the precomputed discrete negative Laplacian without the 1/h^2 factor.
Ah = Precomputed( idx ).Ah;

% Computes the Euclidean Hessian in factorized format:
EH.U = [ Ah * H_amb.U, H_amb.U ];
EH.V = [ H_amb.V, Ah * H_amb.V ];
EH.S = blkdiag( H_amb.S, H_amb.S );

% Apply homogeneous Dirichlet conditions to the output.
EH = Dirichlet_on_struct( EH );

end