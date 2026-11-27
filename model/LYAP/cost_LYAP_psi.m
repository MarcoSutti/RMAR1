function [ psi ] = cost_LYAP_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )

% function [ psi ] = cost_LYAP_psi( Wh_mat, vh, pars, Gamma_h, Precomputed )
% Purpose: Computes the dense LYAP coarse objective by subtracting the linear
%          correction from the physical cost.
% Created:     10.03.2020
% Last change: 2026.10.21

% This callback forms dense matrices on the coarsest grid.

F = cost_LYAP_f( Wh_mat, pars, Gamma_h, Precomputed );

psi = F - ddotXY( vh, Wh_mat );   % trace(vh'*Wh);

end