function [ F ] = cost_SACE_f_from_struct( Wh, pars, Gamma_h, Precomputed )

% function [ F ] = cost_SACE_f_from_struct( Wh, pars, Gamma_h, Precomputed )
% Purpose: Computes the stationary Allen-Cahn cost function value from the
%          factorised form of Wh without forming the full matrix.
% Created:     2026.11.04
% Last change: 2026.11.04

%   Wh represents U*S*V'. Hadamard products are exact and untruncated.
%   The constant 1/4 in the double-well potential is omitted.
%   Gamma_h = [ ] selects the unforced stationary equation.

Wh = Dirichlet_on_struct( Wh );
n_h = size( Wh.U, 1 );
area = 1/( n_h-1 )^2;
idx = log2( n_h-1 ) - pars.lev_coarsest + 1;
L = Precomputed( idx ).L;

G = Wh.U * Wh.S;
V = Wh.V;
GtG = G'*G;
VtV = V'*V;
LG = L*G;
LV = L*V;
gradient_term = 0.5*pars.epsilon * trace( ( LG'*LG )*VtV + GtG*( LV'*LV ) );

% Absorb the core before Hadamard products to keep their cores sparse.
Wh_nl = struct( 'U', G, 'S', speye( size( G, 2 ) ), 'V', V );
Wh_sq = getFactorizedHadamard( Wh_nl, Wh_nl );
G_sq = Wh_sq.U * Wh_sq.S;
V_sq = Wh_sq.V;
potential = -0.5 * trace( GtG*VtV ) ...
    + 0.25 * trace( ( G_sq'*G_sq )*( V_sq'*V_sq ) );

forcing = 0;
if ~isempty( Gamma_h )
    G_Gamma = Gamma_h( idx ).U * Gamma_h( idx ).S;
    forcing = trace( ( G_Gamma'*G )*( V'*Gamma_h( idx ).V ) );
end
F = area * ( gradient_term + potential - forcing );
end
