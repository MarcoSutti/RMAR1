function [ egrad_psi ] = egrad_NPDE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )

% function [ egrad_psi ] = egrad_NPDE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )
% Purpose: Computes the Euclidean gradient of the dense coarse objective for
%          the cubic NPDE model.
% Created:     10.03.2020
% Last change: 2026.10.21

% This callback forms dense matrices on the coarsest grid.

egrad = egrad_NPDE_f( Wh_mat, pars, Gamma_h, Precomputed );

egrad_psi = egrad - vh;

end