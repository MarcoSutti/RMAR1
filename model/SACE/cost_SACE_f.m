function [ F ] = cost_SACE_f( Wh_mat, pars, Gamma_h, Precomputed )

% function [ F ] = cost_SACE_f( Wh_mat, pars, Gamma_h, Precomputed )
% Purpose: Computes the stationary Allen-Cahn cost function value in dense
%          matrix format with homogeneous Dirichlet boundary conditions.
% Created:     2026.11.04
% Last change: 2026.11.04

%   The energy density is epsilon*|grad w|^2/2 - w^2/2 + w^4/4 - gamma*w.
%   The constant 1/4 in the double-well potential is omitted.
%   Gamma_h = [ ] selects the unforced stationary equation.

Wh_mat = Dirichlet_on_mat( Wh_mat );
n_h = size( Wh_mat, 1 );
h = 1/( n_h-1 );
area = h^2;
idx = log2( n_h-1 ) - pars.lev_coarsest + 1;

L_tilde = Precomputed( idx ).L( 1:end-1, : );
delta_w_x = L_tilde * Wh_mat( :, 1:end-1 );
delta_w_y = Wh_mat( 1:end-1, : ) * L_tilde';
Wh_sq = Wh_mat.^2;

potential = -Wh_sq/2 + Wh_sq.^2/4;
forcing = 0;
if ~isempty( Gamma_h )
    Gamma = Gamma_h( idx ).U * Gamma_h( idx ).S * Gamma_h( idx ).V';
    forcing = sum( sum( Gamma.*Wh_mat ) );
end
F = area * ( 0.5*pars.epsilon * sum( sum( delta_w_x.^2 + delta_w_y.^2 ) ) ...
    + sum( sum( potential ) ) - forcing );
end
