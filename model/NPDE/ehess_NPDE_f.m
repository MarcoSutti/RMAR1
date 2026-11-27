function [ ehess ] = ehess_NPDE_f( X, H, pars, Precomputed )

% function [ ehess ] = ehess_NPDE_f( X, H, pars, Precomputed )
% Purpose: Computes the directional derivative of the gradient along the
%          direction of H.
% Created:     09.03.2020
% Last change: 2026.10.24

%--------------------------------------------------------------------------
n_h = size( X, 1 );
h = 1/( n_h-1 );
area = h^2;
%--------------------------------------------------------------------------
lev = log2( n_h-1 );
idx = lev - pars.lev_coarsest + 1;
%--------------------------------------------------------------------------
% Load the precomputed discrete negative Laplacian without the 1/h^2 factor.
Ah = Precomputed( idx ).Ah;
%--------------------------------------------------------------------------
ehess_1 = Ah * H + H * Ah';

ehess_2 = 2 * pars.lambda * X.*H + pars.lambda * H;

ehess = ehess_1 + area * ehess_2;

ehess = Dirichlet_on_mat( ehess );

end