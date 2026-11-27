function [ ehess ] = ehess_LYAP_f( X, H, pars, Precomputed )

% function [ ehess ] = ehess_LYAP_f( X, H, pars, Precomputed )
% Purpose: Computes the directional derivative of the gradient along the
%          direction of H.
% Created:     09.03.2020
% Last change: 2026.10.24

%--------------------------------------------------------------------------
idx = pars.lev - pars.lev_coarsest + 1;
%--------------------------------------------------------------------------
% Load the precomputed discrete negative Laplacian without the 1/h^2 factor.
Ah = Precomputed( idx ).Ah;
%--------------------------------------------------------------------------
ehess = Ah * H + H * Ah';
ehess = Dirichlet_on_mat( ehess );

end