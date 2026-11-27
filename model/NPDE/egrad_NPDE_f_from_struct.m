function [ EG ] = egrad_NPDE_f_from_struct( Wh, pars, Gamma_h, Precomputed )

% function [ EG ] = egrad_NPDE_f_from_struct( Wh, pars, Gamma_h, Precomputed )
% Purpose: Computes the Euclidean gradient in low-rank format.
% Created:     23.07.2019
% Last change: 2026.10.24

Wh = Dirichlet_on_struct( Wh );

%--------------------------------------------------------------------------
n_h = size( Wh.U, 1 );
h = 1/( n_h-1 ); 
area = h^2;
%--------------------------------------------------------------------------
lev = log2( n_h-1 );
idx = lev - pars.lev_coarsest + 1;
%--------------------------------------------------------------------------
% Load the precomputed discrete negative Laplacian without the 1/h^2 factor.
Ah = Precomputed( idx ).Ah;
%--------------------------------------------------------------------------
% Form the exact factorized Hadamard square.
Wh_sq = getFactorizedHadamard( Wh, Wh );
%--------------------------------------------------------------------------
% Combine the linear reaction and Laplacian terms in the output factors.
EG.U = [ ( Ah + pars.lambda * area * speye( n_h ) ) * Wh.U, Wh.U, Wh_sq.U, Gamma_h( idx ).U ];
EG.V = [ Wh.V, Ah * Wh.V, Wh_sq.V, Gamma_h( idx ).V ];
EG.S = blkdiag( Wh.S, Wh.S, pars.lambda * area * Wh_sq.S, -area * Gamma_h( idx ).S );

% Apply homogeneous Dirichlet conditions to the output.
EG = Dirichlet_on_struct( EG );

end
