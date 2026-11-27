function [ x, cost, smooth_info ] = rmar1SmoothRestarted( problem, x, options, num_accepted_target, max_attempts )

% function [ x, cost, smooth_info ] = rmar1SmoothRestarted( problem, x, options, num_accepted_target, max_attempts )
% Purpose: Performs accepted RAR1 smoothing steps by restarting
%          single-attempt solves while retaining regularization and
%          derivative-cache state.
% Created:     Not recorded
% Last change: 2026.11.04

%   Nov 4, 2026:
%       Retain stable-difference retries below the nominal minimum step.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Numerical safeguards introduced in the precision study of 2026.09.17.

%==========================================================================
% RAR1 smoother with a prescribed number of ACCEPTED steps.
%
% The standard rmar1RAR1 uses options.maxiter as the number of AR1 attempts.
% Multilevel smoothing specifies an accepted-step target.
%
%       num_accepted_target = number of accepted smoothing steps.
%
% This wrapper repeatedly calls rmar1RAR1 with maxiter = 1, while carrying
% forward lambda_inner and the current cost, gradient and StoreDB cache.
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

%----------------------------------------------------------------------
% Options used for one AR1 attempt at a time.
%----------------------------------------------------------------------

options_call = options;
stable_costdiff = isfield( problem, 'stable_costdiff' ) && ...
    isa( problem.stable_costdiff, 'function_handle' );

% Important: each call to rmar1RAR1 performs at most ONE AR1 attempt.
options_call.maxiter = 1;

% Suppress per-attempt console output.
options_call.verbosity = 0;

lambda_current = [ ];
% This local state never crosses smoothing calls or coarse-model changes.
ar1_state = [ ];

total_tic = tic( );

%----------------------------------------------------------------------
% Repeat until enough ACCEPTED steps have been obtained.
%----------------------------------------------------------------------

while accepted_steps < num_accepted_target && ...
        total_attempts < max_attempts

    % After the first attempt, continue from the lambda_inner produced by the
    % preceding AR1 attempt.
    if ~isempty( lambda_current )
        options_call.lambda_0 = lambda_current;
    end

    % One AR1 attempt.
    [ x, cost, info_one, options_merged, ar1_state ] = ...
        rmar1RAR1( problem, x, options_call, ar1_state );

    % rmar1RAR1 can stop before performing an actual attempt, e.g. because the
    % gradient norm already satisfies its stopping criterion.
    if isfield( options_merged, 'audit_precision_stop' ) && options_merged.audit_precision_stop
        stopped_early = true;
        smooth_info.precision_limited = true;
        if stable_costdiff
            stop_message = 'Local update cannot be represented in the factors.';
        else
            stop_message = 'Local smoothing stopped at cost resolution; not global convergence.';
        end
        break
    end
    if numel( info_one ) < 2 || info_one( end ).iter == 0

        stopped_early = true;
        stop_message = ...
            'rmar1RAR1 stopped before performing another smoothing attempt.';

        break
    end

    total_attempts = total_attempts + 1;

    % Values before and after this AR1 attempt.
    lambda_before = info_one( 1 ).lambda;
    lambda_after = info_one( end ).lambda;

    rho_attempt = info_one( end ).rho;
    accepted_attempt = info_one( end ).accepted;
    stepsize_attempt = info_one( end ).stepsize;

    % Save history.
    rho_hist( total_attempts ) = rho_attempt;
    accepted_hist( total_attempts ) = accepted_attempt;
    lambda_before_hist( total_attempts ) = lambda_before;
    lambda_after_hist( total_attempts ) = lambda_after;
    stepsize_hist( total_attempts ) = stepsize_attempt;

    % Count only SUCCESSFUL smoothing steps.
    if accepted_attempt

        accepted_steps = accepted_steps + 1;

    else

        rejected_steps = rejected_steps + 1;

    end

    % Carry the updated lambda_inner to the next attempt.
    lambda_current = lambda_after;

    % Use the fully merged rmar1RAR1 options for the next call.
    options_call = options_merged;
    options_call.maxiter = 1;
    options_call.verbosity = 0;
    options_call.lambda_0 = lambda_current;

    % Mimic the minimum-step-size stopping logic of rmar1RAR1 across calls.
    if ~stable_costdiff && accepted_steps < num_accepted_target && ...
            stepsize_attempt < options_merged.minstepsize

        stopped_early = true;

        stop_message = sprintf( ...
            'Step size %.3e smaller than minstepsize %.3e.', ...
            stepsize_attempt, options_merged.minstepsize );

        break
    end

    % Since each call to rmar1RAR1 restarts its own clock, enforce maxtime
    % cumulatively at the wrapper level.
    if accepted_steps < num_accepted_target && ...
            toc( total_tic ) >= options_merged.maxtime

        stopped_early = true;
        stop_message = 'Maximum smoothing time reached.';

        break
    end

end

%----------------------------------------------------------------------
% Check whether max_attempts was reached.
%----------------------------------------------------------------------

if accepted_steps < num_accepted_target && ...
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