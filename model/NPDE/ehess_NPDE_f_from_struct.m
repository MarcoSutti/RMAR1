function [ EH ] = ehess_NPDE_f_from_struct( X, H, pars, Precomputed )

% function [ EH ] = ehess_NPDE_f_from_struct( X, H, pars, Precomputed )
% Purpose: Computes the directional derivative of the gradient along the
%          direction of H.
% Created:     10.03.2020
% Last change: 2026.10.24

%--------------------------------------------------------------------------
idx = pars.lev - pars.lev_coarsest + 1;
area = 2^( -2*pars.lev );
%--------------------------------------------------------------------------

X = Dirichlet_on_struct( X );

% Convert H to the ambient space format:
H_amb.U = [ X.U*H.M + H.Up, X.U ];
[ n_h, k_h ] = size( H_amb.U );
H_amb.S = eye( k_h );
H_amb.V = [ X.V, H.Vp ];

% Ensure the direction H respects homogeneous Dirichlet conditions
H_amb = Dirichlet_on_struct( H_amb );

%--------------------------------------------------------------------------
% Load the precomputed discrete negative Laplacian without the 1/h^2 factor.
Ah = Precomputed( idx ).Ah;
%--------------------------------------------------------------------------
X_Hadamard_H = getFactorizedHadamard( X, H_amb );
%--------------------------------------------------------------------------
% Combine the linear reaction and Laplacian terms in the output factors.
EH.U = [ ( Ah + pars.lambda * area * speye( n_h ) ) * H_amb.U, H_amb.U, X_Hadamard_H.U ];
EH.V = [ H_amb.V, Ah * H_amb.V, X_Hadamard_H.V ];
EH.S = blkdiag( H_amb.S, H_amb.S, 2 * pars.lambda * area * X_Hadamard_H.S );

% Apply homogeneous Dirichlet conditions to the output.
EH = Dirichlet_on_struct( EH );

end
