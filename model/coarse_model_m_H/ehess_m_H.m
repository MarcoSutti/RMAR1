function [ EHESS ] = ehess_m_H( X, H, XH, lambda_k, pb_C )

% function [ EHESS ] = ehess_m_H( X, H, XH, lambda_k, pb_C )
% Purpose: Computes the Euclidean Hessian of m_k^H in low-rank format.
%          D(grad m_k^H)(X)[H] = D(grad f^H)(X)[H] + lambda_k * P_{T_XH M}(H).
% Created:     2026.04.13
% Last change: 2026.10.24

EH_f = pb_C.ehess( X, H );

H_amb = pb_C.M.tangent2ambient( X, H );

UUtHu = XH.U*( XH.U'*H_amb.U );
VVtHv = XH.V*( XH.V'*H_amb.V );

EHESS.U = [ EH_f.U, lambda_k*UUtHu, lambda_k*H_amb.U, -lambda_k*UUtHu ];
EHESS.V = [ EH_f.V, H_amb.V, VVtHv, VVtHv ];
EHESS.S = blkdiag( EH_f.S, H_amb.S, H_amb.S, H_amb.S );

end