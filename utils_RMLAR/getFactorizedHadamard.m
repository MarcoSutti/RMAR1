function [ X_Hadamard_Y ] = getFactorizedHadamard( X, Y )

% function [ X_Hadamard_Y ] = getFactorizedHadamard( X, Y )
% Purpose: Given two X and Y matrices in the factorized form USV', computes
%          the Hadamard product X.*Y in the same factorized format, i.e.,
%          without forming the full matrices.
% Created:     19.06.2019
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble in the RMLAR documentation style.
%       Previous last-change date recorded in this file: 19.03.2020.

% Reference: Kressner and Tobler, 2014, "Algorithm 941: Htucker—a matlab
%            toolbox for tensors in hierarchical Tucker format", §7.

%   March 19, 2020:
%       Adopted Laurent Sorber's kr.m for the Khatri-Rao products.

% Use the kr.m implemented by Laurent Sorber (Laurent.Sorber@cs.kuleuven.be)

X_Hadamard_Y.U = kr( X.U', Y.U' )';
X_Hadamard_Y.S = kron( X.S, Y.S );
X_Hadamard_Y.V = kr( X.V', Y.V' )';

end