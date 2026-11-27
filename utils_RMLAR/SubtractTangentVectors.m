function [ xi ] = SubtractTangentVectors( zeta, eta )

% function [ xi ] = SubtractTangentVectors( zeta, eta )
% Purpose: Returns xi = zeta - eta, i.e., the subtraction of two tangent
%          vectors given in "tangent vector format" on the tangent space to
%          the Riemannian manifold of fixed rank matrices.
% Created:     10.04.2019
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble in the RMLAR documentation style.
%       Previous last-change date recorded in this file: 16.04.2019.

% vectors given in "tangent vector format" on the tangent space to the
% Riemannian manifold of fixed rank matrices.

xi.M = zeta.M  - eta.M;
xi.Up = zeta.Up - eta.Up;
xi.Vp = zeta.Vp - eta.Vp;

end