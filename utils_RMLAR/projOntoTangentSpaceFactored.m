function [ PZ ] = projOntoTangentSpaceFactored( XH, Z )

% function [ PZ ] = projOntoTangentSpaceFactored( XH, Z )
% Purpose: Computes the orthogonal tangent projection at XH entirely in
%          ambient factorised format without forming the full matrix.
% Created:     2026.09.16
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Orthogonal tangent projection, entirely in ambient U*S*V' format.
% XH.U and XH.V are orthonormal. Z factors need not be orthonormal;
% Z.S may be full and the matrix may be rectangular.
% Output factors are NOT an orthonormal manifold point. They represent
% P(Z)=U*U'*Z+Z*V*V'-U*U'*Z*V*V' with at most 2*K columns.

ZV = Z.U * ( Z.S * ( Z.V' * XH.V ) );
ZtU = Z.V * ( Z.S' * ( Z.U' * XH.U ) );
UtZV = XH.U' * ZV;
PZ.U = [ ZV, XH.U ];
PZ.S = eye( 2*size( XH.U, 2 ) );
PZ.V = [ XH.V, ZtU-XH.V*UtZV' ];
end
