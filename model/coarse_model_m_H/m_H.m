function [ F, q ] = m_H( X, XH, lambda_k, psi_H )

% function [ F, q ] = m_H( X, XH, lambda_k, psi_H )
% Purpose: Evaluates the regularized coarse model in factorised format using
%          the tangent projection of the displacement from XH.
% Created:     Not recorded
% Last change: 2026.10.24

% Regularized coarse model in factored form.
% q = ||P_XH(X-XH)||_F^2. XH.U and XH.V must be orthonormal;
% X and XH have the same fixed rank. No n-by-n matrix is formed.
%
% Form D*V_H and D'*U_H through differences of the input factors.
% This avoids subtracting nearly equal squared norms and returns q=0
% exactly when the input factors coincide, even with rounded bases.

dU = X.U-XH.U;
dS = X.S-XH.S;
dV = X.V-XH.V;
A = X.U'*XH.U;
B = X.V'*XH.V;
DV = dU*( X.S*B ) + XH.U*( dS*B + XH.S*( dV'*XH.V ) );
DtU = dV*( X.S'*A ) + XH.V*( dS'*A + XH.S'*( dU'*XH.U ) );

% Orthogonal tangent components at XH: U_H*C*V_H' + Up*V_H' + U_H*Vp'.
C = XH.U'*DV;
Up = DV-XH.U*C;
Vp = DtU-XH.V*( XH.V'*DtU );
q = norm( C, 'fro' )^2 + norm( Up, 'fro' )^2 + norm( Vp, 'fro' )^2;
F = psi_H( X ) + ( 0.5*lambda_k )*q;
end
