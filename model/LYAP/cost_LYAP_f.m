function [ F ] = cost_LYAP_f( Wh_mat, pars, Gamma_h, Precomputed )

% function [ F ] = cost_LYAP_f( Wh_mat, pars, Gamma_h, Precomputed )
% Purpose: Computes the LYAP cost function value from the dense matrix
%          Wh_mat.
% Created:     02.07.2019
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
% Form the elementwise product with the forcing.
Gamma_U = Gamma_h_mat.*Wh_mat;

% Use the precomputed forward-difference matrix at this level.
L_tilde = Precomputed( idx ).L( 1:end-1, : );

delta_w_x = L_tilde * Wh_mat( :, 1:end-1 );
delta_w_y = Wh_mat( 1:end-1, : ) * L_tilde';

% Combine the discrete gradient energy and forcing term.
F = 0.5 * area * sum( sum( delta_w_x.^2 + delta_w_y.^2 ) ) ...
    - area * sum( sum( Gamma_U ) );

end
