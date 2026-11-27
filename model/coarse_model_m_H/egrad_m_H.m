function [ EGRAD ] = egrad_m_H( X, XH, VH, lambda_k, pb_C )

% function [ EGRAD ] = egrad_m_H( X, XH, VH, lambda_k, pb_C )
% Purpose: Computes the Euclidean gradient of m_k^H in low-rank format.
% Created:     2026.04.13
% Last change: 2026.10.24

EG = pb_C.egrad( X );   % gradient of fH

VH_amb = pb_C.M.tangent2ambient( XH, VH );   % convert to factorized format in the ambient space

lambda_k_UUtXu = lambda_k*XH.U*( XH.U'*X.U );
VVtXv = XH.V*( XH.V'*X.V );

EGRAD.U = [ EG.U, VH_amb.U, lambda_k_UUtXu, lambda_k*X.U, -lambda_k_UUtXu, -lambda_k*XH.U ];
EGRAD.V = [ EG.V, VH_amb.V, X.V, VVtXv, VVtXv, XH.V ];
EGRAD.S = blkdiag( EG.S, VH_amb.S, X.S, X.S, X.S, XH.S );

end