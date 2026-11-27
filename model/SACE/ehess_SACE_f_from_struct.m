function [ EH ] = ehess_SACE_f_from_struct( X, H, pars, Precomputed )

% function [ EH ] = ehess_SACE_f_from_struct( X, H, pars, Precomputed )
% Purpose: Computes the stationary Allen-Cahn Euclidean Hessian action along
%          a fixed-rank tangent vector in factorised format.
% Created:     2026.11.04
% Last change: 2026.11.04

%   H has fields M, Up and Vp, representing the ambient direction
%   X.U*H.M*X.V' + H.Up*X.V' + X.U*H.Vp'. The output has fields U, S, V.
%   Hadamard products are exact and untruncated; the forcing has no Hessian.

X = Dirichlet_on_struct( X );
n_h = size( X.U, 1 );
area = 1/( n_h-1 )^2;
idx = log2( n_h-1 ) - pars.lev_coarsest + 1;
Ah = Precomputed( idx ).Ah;

H_amb.U = [ X.U*H.M + H.Up, X.U ];
H_amb.S = speye( size( H_amb.U, 2 ) );
H_amb.V = [ X.V, H.Vp ];
H_amb = Dirichlet_on_struct( H_amb );

% Keep the nonlinear core sparse instead of allocating a dense k^6 block.
X_nl = struct( 'U', X.U*X.S, 'S', speye( size( X.S, 2 ) ), 'V', X.V );
X_sq = getFactorizedHadamard( X_nl, X_nl );
X_sq_H = getFactorizedHadamard( X_sq, H_amb );

EH.U = [ ( pars.epsilon*Ah - area*speye( n_h ) )*H_amb.U, ...
    H_amb.U, X_sq_H.U ];
EH.S = blkdiag( H_amb.S, pars.epsilon*H_amb.S, 3*area*X_sq_H.S );
EH.V = [ H_amb.V, Ah*H_amb.V, X_sq_H.V ];
EH = Dirichlet_on_struct( EH );
end
