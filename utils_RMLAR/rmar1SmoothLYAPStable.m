function [ x, cost, smooth_info ] = rmar1SmoothLYAPStable( problem, x, options, num_accepted_target, max_attempts )

% function [ x, cost, smooth_info ] = rmar1SmoothLYAPStable( problem, x, options, num_accepted_target, max_attempts )
% Purpose: Performs accepted RAR1 smoothing steps for the physical LYAP
%          problem using stable objective differences.
% Created:     Not recorded
% Last change: 2026.11.13

%   Nov 12, 2026:
%       Supply current gradients to explicitly advertised stopping callbacks.
%
%   Oct 27, 2026:
%       Use realized factor displacement for numerical stopping, allowing
%       representable small steps and adaptive retries within fixed budgets.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Numerical safeguards introduced in the precision study of 2026.09.17.

assert( isfield( problem, 'stable_costdiff' ) && ...
    isa( problem.stable_costdiff, 'function_handle' ), ...
    'StableSmooth:Decrease', 'Missing physical LYAP stable difference.' );

%==========================================================================
% RAR1 smoother with a prescribed number of ACCEPTED steps.
%
% The standard rmar1RAR1 uses options.maxiter as the number of AR1 attempts.
% Multilevel smoothing specifies an accepted-step target.
%
%       num_accepted_target = number of accepted smoothing steps.
%
% One internal loop carries lambda_inner, cost, gradient and StoreDB across attempts.
% Callback/finite-time configurations retain the validated restarted wrapper.
%
% Thus, rejected attempts do NOT count as smoothing steps, but they still
% modify lambda_inner exactly according to the update performed by rmar1RAR1.
%
% Inputs:
%   problem               Manopt problem
%   x                     initial point
%   options               options for rmar1RAR1
%   num_accepted_target   desired number of accepted steps
%   max_attempts          maximum total number of AR1 attempts
%
% Outputs:
%   x                     final point
%   cost                  final cost
%   smooth_info           diagnostics
%
%==========================================================================

if nargin < 4 || isempty( num_accepted_target )
    num_accepted_target = 1;
end

if nargin < 5 || isempty( max_attempts )
    max_attempts = max( 20, 5*num_accepted_target );
end

if num_accepted_target < 0
    error( 'num_accepted_target must be nonnegative.' );
end

if max_attempts < num_accepted_target
    error( 'max_attempts must be >= num_accepted_target.' );
end

%----------------------------------------------------------------------
% Initialize diagnostics
%----------------------------------------------------------------------

accepted_steps = 0;
total_attempts = 0;
rejected_steps = 0;

rho_hist = zeros( max_attempts, 1 );
accepted_hist = false( max_attempts, 1 );
lambda_before_hist = zeros( max_attempts, 1 );
lambda_after_hist = zeros( max_attempts, 1 );
stepsize_hist = zeros( max_attempts, 1 );

stopped_early = false;
stop_message = '';
smooth_info.precision_limited = false;

% No smoothing requested.
if num_accepted_target == 0

    cost = problem.cost( x );

    smooth_info.accepted_steps = 0;
    smooth_info.rejected_steps = 0;
    smooth_info.total_attempts = 0;
    smooth_info.target_accepted_steps = 0;
    smooth_info.max_attempts = max_attempts;

    smooth_info.lambda_initial = NaN;
    smooth_info.lambda_final = NaN;

    smooth_info.rho = [ ];
    smooth_info.accepted = [ ];
    smooth_info.lambda_before = [ ];
    smooth_info.lambda_after = [ ];
    smooth_info.stepsize = [ ];

    smooth_info.stopped_early = false;
    smooth_info.stop_message = 'No smoothing requested.';

    return
end

% Merge defaults once per smoothing call (same precedence as rmar1RAR1).
    localdefaults.minstepsize = 1e-10;
    localdefaults.maxiter = 5000;
    localdefaults.tolgradnorm = 1e-6;
    localdefaults.maxtime = inf;
    localdefaults.lambda_min = 1e-10;
    localdefaults.lambda_0 = 1.0;
    localdefaults.eta_1 = 0.1;
    localdefaults.eta_2 = 0.9;
    localdefaults.gamma_1 = 0.1;
    localdefaults.gamma_2 = 0.05;
    localdefaults.gamma_3 = 2;
    localdefaults.storedepth = 2;

    localdefaults = mergeOptions( getGlobalDefaults( ), localdefaults );
    if ~exist( 'options', 'var' ) || isempty( options )
        options = struct( );
    end
    options = mergeOptions( localdefaults, options );

options.maxiter = 1;
options.verbosity = 0;
% User callbacks observe per-attempt solver statistics in the restarted
% implementation. Preserve that interface, and finite-clock behavior, using
% the validated cached wrapper for these non-benchmark configurations.
if isfield( options, 'statsfun' ) || isfield( options, 'stopfun' ) || ...
        ~isinf( options.maxtime ) || options.maxtime < 0 || ...
        isempty( x ) || ~canGetCost( problem ) || ~canGetGradient( problem )
    [ x, cost, smooth_info ] = rmar1SmoothRestarted( problem, x, options, ...
        num_accepted_target, max_attempts );
    return
end
M = problem.M;
storedb = StoreDB( options.storedepth );
key = storedb.getNewKey( );
[ cost, grad ] = getCostGrad( problem, x, storedb, key );
gradnorm = M.norm( x, grad );
lambda_inner = options.lambda_0;
% Apply the restarted solver's initial stopping test before each attempt.
% With infinite maxtime and no callbacks, the elapsed time has no effect.
% Only an explicitly advertised callback receives a precomputed gradient.
stop_with_gradient = isfield( problem, 'coarse_stopfun' ) && ...
    isfield( problem, 'coarse_stopfun_with_gradient' ) && ...
    isequal( problem.coarse_stopfun, problem.coarse_stopfun_with_gradient );
check = struct( 'iter', 0, 'cost', cost, 'gradnorm', gradnorm, 'lambda', lambda_inner, ...
    'stepsize', NaN, 'time', 0, 'rho', inf, 'accepted', true );
while accepted_steps < num_accepted_target && total_attempts < max_attempts
    % The fixed coarse objective may already satisfy its accuracy target.
    % This callback is separate from Manopt's options.stopfun so stable
    % acceptance arithmetic is retained for these coarse experiments.
    if isfield( problem, 'coarse_stopfun' )
        if stop_with_gradient
            target = problem.coarse_stopfun( x, grad );
        else
            target = problem.coarse_stopfun( x );
        end
        if target.criterion_met || ~target.numerical_valid
            stopped_early = true;
            stop_message = 'Fixed coarse-model stopping criterion reached.';
            if ~target.numerical_valid
                stop_message = target.failure_reason;
            end
            break
        end
    end
    check.cost = cost;
    check.gradnorm = gradnorm;
    check.lambda = lambda_inner;
    if stoppingcriterion( problem, x, options, check, 1 )
        stopped_early = true;
        stop_message = 'rmar1RAR1 stopped before performing another smoothing attempt.';
        break
    end
    audit_pred = gradnorm^2 / lambda_inner;
    assert( isfinite( audit_pred ) && audit_pred>0, ...
        'StableSmooth:Prediction', 'Invalid quadratic prediction.' );
    step = problem.M.lincomb( x, -1/lambda_inner, grad );
    stepnorm = gradnorm /lambda_inner;
    newx = M.retr( x, step );
    newkey = storedb.getNewKey( );
    newcost = getCost( problem, newx, storedb, newkey );
    [ audit_ared, delta_norm ] = problem.stable_costdiff( x, newx );
    if delta_norm <= 8*eps*norm( x.S, 'fro' )
        storedb.removefirstifdifferent( newkey, key );
        stopped_early = true;
        smooth_info.precision_limited = true;
        stop_message = 'Local LYAP update cannot be represented in the factors.';
        break
    end
    rho = lambda_inner * audit_ared / gradnorm^2;
    lambda_before = lambda_inner;
    if rho >= options.eta_1
        accept = true;
        storedb.removefirstifdifferent( key, newkey );
        x = newx;
        key = newkey;
        [ cost, grad ] = getCostGrad( problem, x, storedb, key );
        gradnorm = M.norm( x, grad );
    else
        accept = false;
        storedb.removefirstifdifferent( newkey, key );
    end
    if rho >= options.eta_2
        lambda_inner = max( options.lambda_min, options.gamma_2*lambda_inner );
    elseif rho >= options.eta_1
        lambda_inner = max( options.lambda_min, options.gamma_1*lambda_inner );
    else
        lambda_inner = options.gamma_3*lambda_inner;
    end
    storedb.purge( );
    total_attempts = total_attempts+1;
    rho_hist( total_attempts ) = rho;
    accepted_hist( total_attempts ) = accept;
    lambda_before_hist( total_attempts ) = lambda_before;
    lambda_after_hist( total_attempts ) = lambda_inner;
    stepsize_hist( total_attempts ) = stepnorm;
    if accept
        accepted_steps = accepted_steps+1;
    else
        rejected_steps = rejected_steps+1;
    end
    if accept && isfield( problem, 'coarse_stopfun' )
        if stop_with_gradient
            target = problem.coarse_stopfun( x, grad );
        else
            target = problem.coarse_stopfun( x );
        end
        if target.criterion_met || ~target.numerical_valid
            stopped_early = true;
            stop_message = 'Fixed coarse-model stopping criterion reached.';
            if ~target.numerical_valid
                stop_message = target.failure_reason;
            end
            break
        end
    end
    % A small nominal tangent step can still give a reliable decrease.
    % Keep adapting lambda_inner until the accepted-step target or attempt cap;
    % the realized-displacement guard above detects unrepresentable trials.
end

%----------------------------------------------------------------------
% Check whether max_attempts was reached.
%----------------------------------------------------------------------

if ~stopped_early && accepted_steps < num_accepted_target && ...
        total_attempts >= max_attempts

    stopped_early = true;

    stop_message = sprintf( ...
        [ 'Maximum number of smoothing attempts reached: %d accepted ' ...
         'steps out of %d requested.' ], ...
        accepted_steps, num_accepted_target );

end

%----------------------------------------------------------------------
% Trim histories
%----------------------------------------------------------------------

rho_hist = rho_hist( 1:total_attempts );
accepted_hist = accepted_hist( 1:total_attempts );
lambda_before_hist = lambda_before_hist( 1:total_attempts );
lambda_after_hist = lambda_after_hist( 1:total_attempts );
stepsize_hist = stepsize_hist( 1:total_attempts );

%----------------------------------------------------------------------
% Output information
%----------------------------------------------------------------------

smooth_info.accepted_steps = accepted_steps;
smooth_info.rejected_steps = rejected_steps;
smooth_info.total_attempts = total_attempts;

smooth_info.target_accepted_steps = num_accepted_target;
smooth_info.max_attempts = max_attempts;

if total_attempts > 0
    smooth_info.lambda_initial = lambda_before_hist( 1 );
    smooth_info.lambda_final = lambda_after_hist( end );
else
    smooth_info.lambda_initial = NaN;
    smooth_info.lambda_final = NaN;
end

smooth_info.rho = rho_hist;
smooth_info.accepted = accepted_hist;
smooth_info.lambda_before = lambda_before_hist;
smooth_info.lambda_after = lambda_after_hist;
smooth_info.stepsize = stepsize_hist;

smooth_info.stopped_early = stopped_early;
smooth_info.stop_message = stop_message;

end
