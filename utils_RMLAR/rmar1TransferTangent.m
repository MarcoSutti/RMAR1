function [ transferred ] = rmar1TransferTangent( source, target, step, P, target_M )

% Purpose: Transfers the ambient tangent matrix with the spatial operator,
%          then projects it onto the target tangent space.
% Created:     2026.11.13
% Last change: 2026.11.13

% Tangent components belong to their anchor's U/V bases. Transferring them
% separately loses the basis rotations introduced by coarse QR/SVD factors.
% This thin representation evaluates P*step_matrix*P' without a dense matrix.
k = size( step.M, 1 );
ambient.U = [ P*source.U, P*step.Up ];
ambient.S = [ step.M, eye( k ); eye( k ), zeros( k ) ];
ambient.V = [ P*source.V, P*step.Vp ];
transferred = target_M.proj( target, ambient );
end
