function [ egrad ] = egrad_NPDE_f( Wh_mat, pars, Gamma_h, Precomputed )

% function [ egrad ] = egrad_NPDE_f( Wh_mat, pars, Gamma_h, Precomputed )
% Purpose: Computes the Euclidean gradient of the cubic NPDE cost
%          function in dense matrix format.
% Created:     23.07.2019
% Last change: 2026.10.24

n_h = size( Wh_mat, 1 );
h = 1/( n_h-1 ); 
area = h^2;
%--------------------------------------------------------------------------
lev = log2( n_h-1 );
idx = lev - pars.lev_coarsest + 1;
%--------------------------------------------------------------------------
Gamma_h_mat = Gamma_h( idx ).U * Gamma_h( idx ).S * Gamma_h( idx ).V';
%--------------------------------------------------------------------------
Wh_mat = Dirichlet_on_mat( Wh_mat );
%--------------------------------------------------------------------------
% Load the precomputed discrete negative Laplacian without the 1/h^2 factor.
Ah = Precomputed( idx ).Ah;

second_term = pars.lambda * Wh_mat.* ( ones( n_h ) + Wh_mat );

egrad = Ah*Wh_mat + Wh_mat*Ah + area * second_term - area * Gamma_h_mat;

egrad = Dirichlet_on_mat( egrad );

end