function [ XH ] = getRestriction( R_Inj, Xh )

% function [ XH ] = getRestriction( R_Inj, Xh )
% Purpose: Performs restriction of Xh and reorthogonalization of its
%          factors U and V, and diagonalization of the core S.
% Created:     23.01.2020
% Last change: 23.01.2020

% Get XH: Apply injection operator on the factorised form of Xh
% NB: injection operator is a better choice than the FW restriction
% operator for the points, because it "preserves" the boundary
% conditions.
% 02.05.2019: Reorthogonalize XH.U and XH.V
[ Qu, Ru ] = qr( R_Inj * Xh.U, 0 );
[ Qv, Rv ] = qr( R_Inj * Xh.V, 0 );
% Diagonalize the core
[ Us, Ss, Vs ] = svd( Ru * Xh.S * Rv' );
XH.U = Qu * Us;
XH.S = Ss;
XH.V = Qv * Vs;

end