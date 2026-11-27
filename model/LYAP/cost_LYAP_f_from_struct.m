function [ F ] = cost_LYAP_f_from_struct( Wh, pars, Gamma_h, Precomputed )

% function [ F ] = cost_LYAP_f_from_struct( Wh, pars, Gamma_h, Precomputed )
% Purpose: Computes the cost function value starting from the factorised
%          form of Wh.
% Created:     17.04.2019
% Last change: 2026.10.24

Wh = Dirichlet_on_struct( Wh );

%--------------------------------------------------------------------------
G = Wh.U * Wh.S;
H = Wh.V;
%--------------------------------------------------------------------------
n_h = size( Wh.U, 1 );
h = 1/( n_h-1 ); 
area = h^2;
%--------------------------------------------------------------------------
lev = log2( n_h-1 );
idx = lev - pars.lev_coarsest + 1;
%--------------------------------------------------------------------------
% Use the precomputed forward-difference matrix at this level.
L = Precomputed( idx ).L;
%--------------------------------------------------------------------------
G_Gamma = Gamma_h( idx ).U * Gamma_h( idx ).S;
H_Gamma = Gamma_h( idx ).V;
%--------------------------------------------------------------------------

% Compute the Frobenius inner product with the forcing from the factors.
sum_hadamard_prod = trace( ( G_Gamma'*G ) * ( Wh.V'*H_Gamma ) );

% Factorized first derivatives
LG = L*G;
LH = L*H;

% Combine the discrete gradient energy and forcing term.
F = 0.5 * area * trace( ( LG'*LG ) * ( H'*H ) + ( LH'*LH ) * ( G'*G ) ) ...
    - area * sum_hadamard_prod;

end