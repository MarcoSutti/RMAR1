function [ problem_model, psi_H, VH, psi_decrease ] = buildCoarseModelStable( ...
    XH, R_Gh, lambda_k, problem_H )

% function [ problem_model, psi_H, VH, psi_decrease ] = buildCoarseModelStable( ...
%     XH, R_Gh, lambda_k, problem_H )
% Purpose: Builds a centered first-order coherent coarse model whose cost and
%          cost differences are evaluated in stable factorised form.
% Created:     Not recorded
% Last change: 2026.11.12

%   Nov 12, 2026:
%       Retain displacement outputs alongside cached model decreases.
%
%   Nov 12, 2026:
%       Cache exact model decreases and use the known zero anchor value.
%
%   Nov 11, 2026:
%       Preserve inherited terms while retaining stable centered costs.

%   Nov 6, 2026:
%       Use stable arithmetic for the original coarse models.

%   Oct 27, 2026:
%       Preserve buildCoarseModel's accumulated terms for lower levels.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

%   The gradient and Hessian come from buildCoarseModel unchanged. The
%   equivalent cost m(X)-m(XH) is evaluated from a stable model difference;
%   in particular, it is exactly zero at XH. This also gives Manopt ARC a
%   centered objective on the coarsest level. The fourth output evaluates
%   the unregularized psi_H(X)-psi_H(Y). Every physical
%   hierarchy problem must provide stable_costdiff(X,Y), returning
%   [cost(X)-cost(Y),norm(Y-X,'fro')]. The property composes recursively.
%
%   rmar1CoherentStableDecrease evaluates differences term by term to
%   preserve small decreases used in acceptance and stopping checks.
%   Centering the cost removes its anchor offset, but two centered
%   costs can still be nearly equal; use stable_costdiff for decreases.

assert( isfield( problem_H, 'stable_costdiff' ) && ...
    isa( problem_H.stable_costdiff, 'function_handle' ), ...
    'StableCoherent:Parent', 'Set stable_costdiff on each physical level.' );
[ problem_model, psi_H, VH ] = buildCoarseModel( XH, R_Gh, lambda_k, problem_H );

% Match the tangent-projected coefficient used by buildCoarseModel's psi_H
% exactly; its linear term is <coefficient,Z-XH> in the ambient metric.
VH_ambient = problem_H.M.tangent2ambient( XH, VH );
coefficient = projOntoTangentSpaceFactored( XH, VH_ambient );
% psi_decrease omits only this level's regularizer (lambda = 0); all
% inherited terms in the coarse approximation remain. stable_costdiff
% includes the current regularizer as well, for the model being solved.
psi_decrease = @( X, Y ) rmar1CoherentStableDecrease( ...
    problem_H, XH, coefficient, 0, X, Y );
% Cost evaluations and stopping checks often request the same anchored pair.
% Two exact entries retain those results without changing nearby decreases.
starts = { XH, [ ] };
ends = { XH, [ ] };
decreases = zeros( 1, 2 );
norms = zeros( 1, 2 );
if size( XH.U, 1 ) <= 65 && size( XH.V, 1 ) <= 65
    anchor_difference = struct( 'dense', zeros( size( XH.U, 1 ), size( XH.V, 1 ) ) );
else
    anchor_difference = struct( 'U', XH.U, 'S', zeros( size( XH.S ) ), 'V', XH.V );
end
differences = { anchor_difference, [ ] };
next_decrease = 2;
problem_model.stable_costdiff = @modelDecrease;
problem_model.stable_costdiff_factors = problem_model.stable_costdiff;
stable_costdiff = problem_model.stable_costdiff;
problem_model.cost = @( X ) -stable_costdiff( XH, X );
% Record the exact fixed anchor and its original centered cost once.
% Stop checks can reuse one decrease for both cost and decrease fields.
problem_model.centered_cost_anchor = XH;
problem_model.centered_anchor_cost = 0;
problem_model.centered_cost_callback = problem_model.cost;
problem_model.centered_decrease_callback = problem_model.stable_costdiff;

    function [ decrease, delta_norm, D ] = modelDecrease( X, Y )
        for index = 1:2
            if ~isempty( starts{index} ) && isequal( starts{index}, X ) && ...
                    isequal( ends{index}, Y )
                decrease = decreases( index );
                delta_norm = norms( index );
                D = differences{index};
                next_decrease = 3-index;
                return
            end
        end
        [ decrease, delta_norm, D ] = rmar1CoherentStableDecrease( ...
            problem_H, XH, coefficient, lambda_k, X, Y );
        starts{next_decrease} = X;
        ends{next_decrease} = Y;
        decreases( next_decrease ) = decrease;
        norms( next_decrease ) = delta_norm;
        differences{next_decrease} = D;
        next_decrease = 3-next_decrease;
    end
end
