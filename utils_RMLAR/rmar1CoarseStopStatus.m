function [ status ] = rmar1CoarseStopStatus( problem, anchor, X, theta_H, min_core_rcond, rgradient )

% function [ status ] = rmar1CoarseStopStatus( problem, anchor, X, theta_H, min_core_rcond, rgradient )
% Purpose: Checks strict model decrease and Riemannian-gradient accuracy
%          (3.12) for a returned coarse point and its total inverse step.
% Created:     Not recorded
% Last change: 2026.11.12

%   Nov 12, 2026:
%       Pass the existing inverse step to the pullback-gradient diagnostic.
%
%   Nov 12, 2026:
%       Accept an already computed Riemannian gradient at the same point.
%
%   Oct 26, 2026:
%       Use the Riemannian model gradient in the accuracy criterion (3.12).

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% The anchor is fixed for the WHOLE coarse solve. In particular, step is
% R_anchor^{-1}(X).

assert( isscalar( theta_H ) && isfinite( theta_H ) && theta_H > 0, ...
    'CoarseStop:Theta', 'theta_H must be positive and finite.' );
if nargin < 5
    min_core_rcond = 0;
end
M = problem.M;
step = M.inv_retr( anchor, X );   % MS: Inverse retraction from the anchor to the current coarse point.
% Retain the existing point/chart-domain guard independently of the norm
% used for the accuracy test.
A = anchor.S + step.M;
status.core_rcond = 0;
if all( isfinite( [ anchor.S( : ); X.S( : ); A( : ) ] ) )
    status.core_rcond = min( [ rcond( anchor.S ), rcond( X.S ), rcond( A ) ] );
end
core_valid = status.core_rcond > 0 && status.core_rcond >= min_core_rcond;
% This fast path applies only to a model centered at this exact anchor.
if isfield( problem, 'centered_cost_anchor' ) && ...
        isfield( problem, 'centered_anchor_cost' ) && ...
        isfield( problem, 'stable_costdiff' ) && ...
        isfield( problem, 'centered_cost_callback' ) && ...
        isfield( problem, 'centered_decrease_callback' ) && ...
        isequal( problem.cost, problem.centered_cost_callback ) && ...
        isequal( problem.stable_costdiff, problem.centered_decrease_callback ) && ...
        isequaln( anchor, problem.centered_cost_anchor )
    decrease = problem.stable_costdiff( anchor, X );
    status.anchor_cost = problem.centered_anchor_cost;
    status.cost = -decrease;
    status.model_decrease = decrease;
else
    status.anchor_cost = problem.cost( anchor );
    status.cost = problem.cost( X );
    % The strict-decrease test needs the sign of even a small reduction.
    % For stable coherent models this callback uses
    % rmar1CoherentStableDecrease, avoiding cancellation in anchor_cost-cost.
    if isfield( problem, 'stable_costdiff' )
        status.model_decrease = problem.stable_costdiff( anchor, X );
    else
        status.model_decrease = status.anchor_cost - status.cost;
    end
end
status.stepnorm = M.norm( anchor, step );   % MS: Norm of the total inverse step at the anchor.
% The pullback norm is retained only as a diagnostic. Its finiteness is
% not an additional requirement of the Riemannian-gradient criterion.
status.pullback_gradnorm = NaN;
status.riemannian_gradnorm = Inf;
if core_valid
    if nargin < 6
        rgradient = problem.rgrad( X );   % MS: Riemannian model gradient at the current coarse point.
    end
    status.riemannian_gradnorm = M.norm( X, rgradient );
    if isfinite( status.riemannian_gradnorm )
        gradient = rmar1OrthographicPullbackGradient( M, anchor, X, rgradient, step );
        status.pullback_gradnorm = M.norm( anchor, gradient );
    end
end
status.threshold = theta_H * status.stepnorm;   % MS: Accuracy threshold in (3.12).
status.theta_H = theta_H;
status.accuracy_gradient = 'riemannian';
status.criterion_reference = '(3.12)';
status.finite = all( isfinite( [ status.anchor_cost, status.cost, ...
    status.model_decrease, status.stepnorm, ...
    status.riemannian_gradnorm, status.threshold ] ) );
status.numerical_valid = core_valid && status.finite;
status.failure_reason = '';
if ~core_valid
    status.failure_reason = 'ill_conditioned_core';
elseif ~status.finite
    status.failure_reason = 'nonfinite_model';
end
status.decrease_met = status.finite && status.model_decrease > 0;   % Strict model decrease in (3.12).
status.accuracy_met = status.finite && status.riemannian_gradnorm <= status.threshold;   % Riemannian-gradient criterion (3.12).
status.criterion_met = status.decrease_met && status.accuracy_met;
status.relative_residual = Inf;
if status.stepnorm > 0
    status.relative_residual = status.riemannian_gradnorm / status.stepnorm;
elseif status.riemannian_gradnorm == 0
    status.relative_residual = 0;
end
status.iteration = 0;
end
