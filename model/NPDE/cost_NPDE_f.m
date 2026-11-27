function [ F ] = cost_NPDE_f( Wh_mat, pars, Gamma_h, Precomputed )

% function [ F ] = cost_NPDE_f( Wh_mat, pars, Gamma_h, Precomputed )
% Purpose: Computes the cost function value of the cubic NPDE model
%          from the dense matrix Wh_mat.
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
% Use the precomputed forward-difference matrix at this level.
L_tilde = Precomputed( idx ).L( 1:end-1, : );

delta_w_x = L_tilde * Wh_mat( :, 1:end-1 );
delta_w_y = Wh_mat( 1:end-1, : ) * L_tilde';

Wh_mat_2 = Wh_mat.^2;
Wh_mat_3 = Wh_mat_2.*Wh_mat;

second_term = pars.lambda * ( ( 1/2 )*Wh_mat_2 + ( 1/3 )*Wh_mat_3 );

second_term_minus_Gamma_u = second_term - Gamma_h_mat.*Wh_mat;

F = 0.5 * area * sum( sum( delta_w_x.^2 + delta_w_y.^2 ) ) ...
    + area * sum( sum( second_term_minus_Gamma_u ) );

end