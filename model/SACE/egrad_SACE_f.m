function [ egrad ] = egrad_SACE_f( Wh_mat, pars, Gamma_h, Precomputed )

% function [ egrad ] = egrad_SACE_f( Wh_mat, pars, Gamma_h, Precomputed )
% Purpose: Computes the Euclidean gradient of the stationary Allen-Cahn cost
%          function in dense matrix format.
% Created:     2026.11.04
% Last change: 2026.11.04

%   The nonlinear reaction is w^3 - w. Gamma_h = [ ] means zero forcing.
%   Ah is the unscaled difference matrix, so its diffusion term already
%   includes the cancellation of the 1/h^2 factor with the h^2 quadrature.

Wh_mat = Dirichlet_on_mat( Wh_mat );
n_h = size( Wh_mat, 1 );
area = 1/( n_h-1 )^2;
idx = log2( n_h-1 ) - pars.lev_coarsest + 1;
Ah = Precomputed( idx ).Ah;

egrad = pars.epsilon * ( Ah*Wh_mat + Wh_mat*Ah' ) ...
    + area * ( Wh_mat.^3 - Wh_mat );
if ~isempty( Gamma_h )
    Gamma = Gamma_h( idx ).U * Gamma_h( idx ).S * Gamma_h( idx ).V';
    egrad = egrad - area*Gamma;
end
egrad = Dirichlet_on_mat( egrad );
end
