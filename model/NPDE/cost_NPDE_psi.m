function [ psi ] = cost_NPDE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )

% function [ psi ] = cost_NPDE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )
% Purpose: Computes the dense coarse objective for the cubic NPDE
%          model by subtracting its linear correction.
% Created:     10.03.2020
% Last change: 2026.10.21

% This callback forms dense matrices on the coarsest grid.

F = cost_NPDE_f( Wh_mat, pars, Gamma_h, Precomputed );

psi = F - ddotXY( vh, Wh_mat );

end