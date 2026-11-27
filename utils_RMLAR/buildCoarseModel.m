function [ problem_model, psi_H, VH ] = buildCoarseModel( XH, R_Gh, lambda_k, problem_H )

% function [ problem_model, psi_H, VH ] = buildCoarseModel( XH, R_Gh, lambda_k, problem_H )
% Purpose: Builds the first-order coherent regularized coarse model and its
%          derivatives using only factorised matrices.
% Created:     Not recorded
% Last change: 2026.11.11

%   Nov 11, 2026:
%       Retain inherited corrections and regularizers for recursive models.

%   Nov 6, 2026:
%       Use stable arithmetic for the original coarse models.

%   Oct 27, 2026:
%       Expose accumulated correction and quadratic terms for recursion.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.16.

% First-order coherent regularized coarse model, with no dense matrices.

GH = problem_H.rgrad( XH );
VH = SubtractTangentVectors( R_Gh, GH );

% The orthogonal projector is self-adjoint:
% <VH,P_XH(X-XH)> = <P_XH(VH),X-XH>.
% Cache its factored coefficient ONCE per model, including the projection
% explicitly rather than assuming perfect floating-point tangency of VH.
VH_ambient = problem_H.M.tangent2ambient( XH, VH );
coefficient = projOntoTangentSpaceFactored( XH, VH_ambient );
anchor_inner = factoredInner( coefficient, XH );
psi_H = @( X ) problem_H.cost( X ) + ...
    ( factoredInner( coefficient, X )-anchor_inner );

% Regularization and derivative implementations are unchanged.
problem_model.M = problem_H.M;
problem_model.cost = @( X ) m_H( X, XH, lambda_k, psi_H );
problem_model.egrad = @( X ) egrad_m_H( X, XH, VH, lambda_k, problem_H );
problem_model.ehess = @( X, H ) ehess_m_H( X, H, XH, lambda_k, problem_H );
M_H = problem_H.M;
egrad_model = problem_model.egrad;
problem_model.rgrad = @( X ) M_H.egrad2rgrad( X, egrad_model( X ) );
% Keep the inherited auxiliary terms separate from the physical objective
% so the next level can restrict them before adding its own terms.
problem_model.coherent_terms = rmar1AppendCoherentTerm( ...
    problem_H, XH, coefficient, lambda_k );
end

function [ value ] = factoredInner( A, B )
% Frobenius inner product. Only thin-factor and small-core products.
value = trace( A.S' * ( A.U'*B.U ) * B.S * ( B.V'*A.V ) );
end
