function [ psi ] = cost_SACE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )

% function [ psi ] = cost_SACE_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )
% Purpose: Computes the dense stationary Allen-Cahn coarse objective by
%          subtracting its linear correction from the physical cost.
% Created:     2026.11.04
% Last change: 2026.11.04

F = cost_SACE_f( Wh_mat, pars, Gamma_h, Precomputed );
psi = F - ddotXY( vh, Wh_mat );
end
