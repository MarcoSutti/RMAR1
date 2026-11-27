function [ egrad_psi ] = egrad_SACE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )

% function [ egrad_psi ] = egrad_SACE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )
% Purpose: Computes the Euclidean gradient of the dense stationary
%          Allen-Cahn coarse objective.
% Created:     2026.11.04
% Last change: 2026.11.04

%   Its Hessian is ehess_SACE_f, since the correction is linear.

egrad = egrad_SACE_f( Wh_mat, pars, Gamma_h, Precomputed );
egrad_psi = egrad - vh;
end
