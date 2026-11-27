function [ ehess ] = ehess_SACE_f( X, H, pars, Precomputed )

% function [ ehess ] = ehess_SACE_f( X, H, pars, Precomputed )
% Purpose: Computes the Euclidean Hessian action of the stationary
%          Allen-Cahn cost function along a dense direction H.
% Created:     2026.11.04
% Last change: 2026.11.04

%   The variational Hessian action is -epsilon*Delta H + (3*w^2 - 1)*H.
%   Both inputs and the output include the homogeneous Dirichlet projection.
%   The forcing is linear in w and does not enter this Hessian action.

X = Dirichlet_on_mat( X );
H = Dirichlet_on_mat( H );
n_h = size( X, 1 );
area = 1/( n_h-1 )^2;
idx = log2( n_h-1 ) - pars.lev_coarsest + 1;
Ah = Precomputed( idx ).Ah;

ehess = pars.epsilon * ( Ah*H + H*Ah' ) ...
    + area * ( 3*X.^2 - 1 ).*H;
ehess = Dirichlet_on_mat( ehess );
end
