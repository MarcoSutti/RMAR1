function [ x, cost, info, options ] = rar1( problem, x, options )

% function [ x, cost, info, options ] = rar1( problem, x, options )
% Purpose: Minimizes a Riemannian objective using adaptive regularization of
%          order one and records every attempted step.
% Created:     Not recorded
% Last change: 2026.11.04

%   Nov 4, 2026:
%       Accept RMAR stable_costdiff callbacks and retain representable
%       small updates without subtracting nearby objective values.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

%   [X, COST, INFO, OPTIONS] = RAR1(PROBLEM, X0, OPTIONS)
%   minimizes f(x) + <grad f(x),s> + lambda_inner*||s||^2/2 exactly.
%   The acceptance ratio uses the unregularized linear Taylor decrease.
%
%   maxiter counts attempted steps, including rejections. minstepsize is
%   disabled by default (0); a positive value stops after an accepted small
%   step and does not certify convergence. INFO(end).converged reports the
%   gradient tolerance; status and stopreason describe every termination.
%   use_wall_clock includes bookkeeping in recorded time and the maxtime check.
%
%   Additional options: lambda_max (realmax), precision_factor (16; 0 disables
%   the cost-resolution check). An optional PROBLEM.costdecrease(x,newx)
%   returns f(x)-f(newx) using problem-specific stable arithmetic, bypassing
%   the check based on absolute cost values. It must use the same objective.
%   If costdecrease is absent, RMAR's stable_costdiff(x,newx) is used; its
%   second output supplies the realized displacement for numerical stopping.
%   In that alias mode, representable steps may be smaller than minstepsize.
%
%   costevals and gradevals count dispatched cost/gradient callback outputs,
%   including costgrad, approximate gradients and FD cost calls. diffevals
%   counts directional derivative callbacks separately. Hidden computations
%   inside user callbacks cannot be counted. lambda_inner is the updated parameter;
%   lambda_before is the parameter used to generate the recorded trial.

    if nargin < 2
        x = [ ];
    end
    if nargin < 3 || isempty( options )
        options = struct( );
    end
    if ~isstruct( options ) || ~isscalar( options )
        error( 'manopt:rar1:InvalidOptions', 'options must be a scalar structure.' );
    end
    if ~canGetCost( problem )
        error( 'manopt:rar1:MissingCost', 'Provide problem.cost or problem.costgrad.' );
    end
    M = problem.M;
    defaults = struct( 'minstepsize', 0, 'maxiter', 5000, ...
        'tolgradnorm', 1e-6, 'maxtime', inf, 'lambda_min', 1e-10, ...
        'lambda_0', 1, 'lambda_max', realmax, 'eta_1', 0.1, 'eta_2', 0.9, ...
        'gamma_1', 0.1, 'gamma_2', 2, 'gamma_3', 2, 'storedepth', 2, ...
        'precision_factor', 16, 'use_wall_clock', false );
    options = mergeOptions( mergeOptions( getGlobalDefaults( ), defaults ), options );
    validateOptions( options );
    if options.use_wall_clock
        wall_clock = tic( );
    end
    stable_difference_alias = ~isfield( problem, 'costdecrease' ) && ...
        isfield( problem, 'stable_costdiff' ) && ...
        isa( problem.stable_costdiff, 'function_handle' );
    if stable_difference_alias
        problem.costdecrease = problem.stable_costdiff;
    end
    stable_decrease = isfield( problem, 'costdecrease' );
    if stable_decrease && ( ~isa( problem.costdecrease, 'function_handle' ) || ...
            nargin( problem.costdecrease ) ~= 2 )
        error( 'manopt:rar1:InvalidProblem', 'costdecrease must accept (x,newx).' );
    end

    counts = struct( 'cost', 0, 'grad', 0, 'diff', 0, 'decrease', 0 );
    % Fixed-arity handles preserve Manopt's callback/store dispatch.
    oracle_names = {'cost', 'costgrad', 'grad', 'egrad', 'approxgrad', ...
                    'partialgrad', 'partialegrad', 'diff'};
    for k = 1:numel( oracle_names )
        name = oracle_names{k};
        if isfield( problem, name )
            problem.( name ) = countedHandle( problem.( name ), name );
        end
    end
    if ~canGetGradient( problem ) && ~canGetApproxGradient( problem )
        warning( 'manopt:getGradient:approx', ...
            'No gradient provided. Using finite differences of the cost.' );
        problem.approxgrad = countedHandle( approxgradientFD( problem ), 'approxgrad' );
    end
    % A costgrad-only trial is evaluated once, caching both outputs.
    combined_trial = ~isfield( problem, 'cost' ) && isfield( problem, 'costgrad' );
    gradient_from_diff = isfield( problem, 'diff' ) && ...
        ~any( isfield( problem, {'costgrad', 'grad', 'egrad', 'partialgrad', 'partialegrad'} ) );

    initial_timer = tic( );
    if isempty( x )
        x = M.rand( );
    end
    storedb = StoreDB( options.storedepth );
    key = storedb.getNewKey( );
    [ cost, grad ] = getCostGrad( problem, x, storedb, key );
    gradnorm = M.norm( x, grad );
    if ~finiteScalar( cost ) || ~finiteScalar( gradnorm ) || gradnorm < 0
        error( 'manopt:rar1:NonfiniteInitialValue', ...
            'The initial cost and gradient norm must be finite real scalars.' );
    end
    lambda_inner = options.lambda_0;
    iter = 0;
    accepted_steps = 0;
    rejected_steps = 0;
    invalid_steps = 0;
    stepnorm = NaN;
    lambda_before = lambda_inner;
    rho = inf;
    actual_decrease = NaN;
    model_decrease = NaN;
    cost_resolution = NaN;
    accept = true;
    trial_valid = true;
    elapsed = toc( initial_timer );
    stats = saveStats( );
    info = repmat( stats, 1, min( 1000, options.maxiter+1 ) );
    status = 'running';
    if options.verbosity >= 2
        fprintf( 'iter\t     cost val\t    grad.norm\t    lambda_inner\t accepted\n' );
    end

    while true
        iteration_timer = tic( );
        if gradnorm <= options.tolgradnorm
            status = 'gradient_tolerance';
            reason = sprintf( 'Gradient norm tolerance reached: %.3e <= %.3e.', ...
                             gradnorm, options.tolgradnorm );
        else
            [ stop, reason ] = stoppingcriterion( problem, x, options, info, iter+1 );
            if stop
                stop_status = {'cost_tolerance', 'gradient_tolerance', ...
                               'max_time', 'max_iterations', 'user_stop', 'user_stop'};
                status = stop_status{stop};
            elseif iter > 0 && accept && ~stable_difference_alias && ...
                    stepnorm < options.minstepsize
                status = 'min_stepsize';
                reason = 'Accepted step below minstepsize; gradient tolerance not reached.';
            end
        end
        if ~strcmp( status, 'running' )
            elapsed = elapsed + toc( iteration_timer );
            break;
        end

        lambda_before = lambda_inner;
        stepnorm = gradnorm / lambda_inner;
        model_decrease = gradnorm * stepnorm;
        if stepnorm == 0
            status = 'precision_limit';
            reason = 'The tangent step norm underflowed to zero.';
            elapsed = elapsed + toc( iteration_timer );
            break;
        end
        rho = -inf;
        actual_decrease = NaN;
        cost_resolution = NaN;
        accept = false;
        trial_valid = isfinite( stepnorm );
        precision_limited = false;
        newkey = [ ];
        newgrad = [ ];
        if trial_valid
            % Split reciprocal scaling only when 1/lambda_inner would overflow.
            if isfinite( 1/lambda_inner )
                step = M.lincomb( x, -1/lambda_inner, grad );
            else
                step = M.lincomb( x, 1/sqrt( lambda_inner ), grad );
                step = M.lincomb( x, -1/sqrt( lambda_inner ), step );
            end
            newx = M.retr( x, step );
            newkey = storedb.getNewKey( );
            if combined_trial
                [ newcost, newgrad ] = getCostGrad( problem, newx, storedb, newkey );
            else
                newcost = getCost( problem, newx, storedb, newkey );
            end
            trial_valid = finiteScalar( newcost );
            if trial_valid
                actual_decrease = cost-newcost;
                if stable_decrease
                    counts.decrease = counts.decrease+1;
                    if stable_difference_alias
                        [ actual_decrease, displacement ] = problem.costdecrease( x, newx );
                        if ~finiteScalar( displacement ) || displacement < 0
                            error( 'manopt:rar1:InvalidDecrease', ...
                                'stable_costdiff must return a finite nonnegative displacement.' );
                        end
                        precision_limited = displacement == 0;
                    else
                        actual_decrease = problem.costdecrease( x, newx );
                    end
                    if ~finiteScalar( actual_decrease )
                        error( 'manopt:rar1:InvalidDecrease', ...
                            'costdecrease must return a finite real scalar.' );
                    end
                    cost_resolution = 0;
                else
                    % No absolute floor: small-scale objectives remain resolvable.
                    cost_resolution = options.precision_factor * eps( class( cost ) ) * ...
                                      max( abs( cost ), abs( newcost ) );
                    precision_limited = options.precision_factor > 0 && ...
                        abs( actual_decrease ) <= cost_resolution;
                    if precision_limited
                        % Exponent comparison avoids underflow of eta_1*pred.
                        log_required = log2( options.eta_1 ) + ...
                                       2*log2( gradnorm ) - log2( lambda_inner );
                        precision_limited = log_required <= log2( cost_resolution );
                    end
                end
                rho = decreaseRatio( actual_decrease, cost, newcost, gradnorm, lambda_inner );
                accept = ~precision_limited && rho >= options.eta_1;
                if accept
                    if ~combined_trial
                        newgrad = getGradient( problem, newx, storedb, newkey );
                    end
                    newgradnorm = M.norm( newx, newgrad );
                    trial_valid = finiteScalar( newgradnorm ) && newgradnorm >= 0;
                    accept = trial_valid;
                end
            end
        end

        if accept
            storedb.removefirstifdifferent( key, newkey );
            x = newx;
            key = newkey;
            cost = newcost;
            grad = newgrad;
            gradnorm = newgradnorm;
            accepted_steps = accepted_steps+1;
        else
            if ~isempty( newkey )
                storedb.removefirstifdifferent( newkey, key );
            end
            rejected_steps = rejected_steps+1;
            invalid_steps = invalid_steps + ~trial_valid;
        end

        if precision_limited
            status = 'precision_limit';
            if stable_difference_alias
                reason = 'Retraction update is not representable; gradient tolerance not reached.';
            else
                reason = 'Cost decrease is below floating-point resolution; gradient tolerance not reached.';
            end
        elseif accept && rho >= options.eta_2
            lambda_inner = max( options.lambda_min, options.gamma_1*lambda_inner );
        elseif ~accept
            if lambda_inner == options.lambda_max
                status = 'lambda_limit';
                reason = 'Rejected trial at lambda_max; gradient tolerance not reached.';
            elseif lambda_inner > options.lambda_max/options.gamma_3
                lambda_inner = options.lambda_max;
            else
                lambda_inner = options.gamma_3*lambda_inner;
            end
        end
        iter = iter+1;
        storedb.purge( );
        if options.storedepth == 0
            % Keep a valid current key for cleanup/statistics, but discard
            % all user intermediate data as requested by storedepth = 0.
            store = struct( 'cost__', cost, 'grad__', grad, 'shared', storedb.shared );
            storedb.setWithShared( store, key );
        end
        elapsed = elapsed + toc( iteration_timer );
        stats = saveStats( );
        if iter+1 > numel( info )
            info( min( 2*numel( info ), options.maxiter+1 ) ) = stats;
        end
        info( iter+1 ) = stats;
        if options.verbosity >= 2
            fprintf( '%5d\t%+.16e\t%.8e\t%.3e\t %d\n', ...
                    iter, cost, gradnorm, lambda_inner, accept );
        end
        if ~strcmp( status, 'running' )
            break;
        end
    end

    info = info( 1:iter+1 );
    info( end ).time = elapsed;
    if options.use_wall_clock
        info( end ).time = toc( wall_clock );
    end
    info( end ).status = status;
    info( end ).stopreason = reason;
    info( end ).converged = gradnorm <= options.tolgradnorm;
    info( end ).precision_limited = strcmp( status, 'precision_limit' );
    % stopfun may request evaluations after the last statistics callback.
    info( end ).costevals = counts.cost;
    info( end ).gradevals = counts.grad;
    info( end ).diffevals = counts.diff;
    info( end ).decreaseevals = counts.decrease;
    if options.verbosity >= 1
        fprintf( '%s\n', reason );
        fprintf( 'Total time: %.6f s (excludes statsfun).\n', elapsed );
        fprintf( 'Callback evaluations: cost %d, gradient %d, directional derivative %d.\n', ...
                counts.cost, counts.grad, counts.diff );
    end

    function [ stats ] = saveStats( )
        stats = struct( 'iter', iter, 'cost', cost, 'gradnorm', gradnorm, ...
            'lambda', lambda_inner, 'lambda_before', lambda_before, 'stepsize', stepnorm, ...
            'time', elapsed, 'rho', rho, 'accepted', accept, ...
            'actualdecrease', actual_decrease, 'modeldecrease', model_decrease, ...
            'costresolution', cost_resolution, 'trialvalid', trial_valid, ...
            'acceptedsteps', accepted_steps, 'rejectedsteps', rejected_steps, ...
            'invalidsteps', invalid_steps, 'status', 'running', 'stopreason', '', ...
            'converged', gradnorm <= options.tolgradnorm, 'precision_limited', false, ...
            'costevals', counts.cost, 'gradevals', counts.grad, ...
            'diffevals', counts.diff, 'decreaseevals', counts.decrease, ...
            'gradient_count_exact', ~gradient_from_diff );
        stats = applyStatsfun( problem, x, storedb, key, options, stats );
        % Include evaluations requested by statsfun; its time remains excluded.
        stats.costevals = counts.cost;
        stats.gradevals = counts.grad;
        stats.diffevals = counts.diff;
        stats.decreaseevals = counts.decrease;
        if options.use_wall_clock
            stats.time = toc( wall_clock );
        end
    end

    function [ handle ] = countedHandle( fun, name )
        switch nargin( fun )
            case 1
                handle = @( a ) callOracle( fun, name, a );
            case 2
                handle = @( a, b ) callOracle( fun, name, a, b );
            case 3
                handle = @( a, b, c ) callOracle( fun, name, a, b, c );
            case 4
                handle = @( a, b, c, d ) callOracle( fun, name, a, b, c, d );
            otherwise
                error( 'manopt:rar1:InvalidProblem', ...
                      '%s must have a fixed Manopt callback signature.', name );
        end
    end

    function [ varargout ] = callOracle( fun, name, varargin )
        if strcmp( name, 'cost' )
            counts.cost = counts.cost+1;
        elseif strcmp( name, 'costgrad' )
            counts.cost = counts.cost+1;
            counts.grad = counts.grad + ( nargout >= 2 );
        elseif strcmp( name, 'diff' )
            counts.diff = counts.diff+1;
        else
            counts.grad = counts.grad+1;
        end
        [ varargout{1:nargout} ] = fun( varargin{:} );
    end
end

function [ yes ] = finiteScalar( value )
yes = isnumeric( value ) && isreal( value ) && isscalar( value ) && isfinite( value );
end

function [ rho ] = decreaseRatio( decrease, cost, newcost, gradnorm, lambda_inner )
% Preserve the ordinary arithmetic; use exponent scaling for extreme values.
numerator = lambda_inner*decrease;
denominator = gradnorm^2;
if isfinite( numerator ) && isfinite( denominator ) && ...
        denominator >= realmin( class( denominator ) ) && ...
        ( abs( numerator ) >= realmin( class( numerator ) ) || decrease == 0 )
    rho = numerator/denominator;
    return;
end
if decrease == 0
    rho = 0;
    return;
end
if isinf( decrease )
    % Both costs are finite, but their difference may exceed realmax.
    scale = max( abs( cost ), abs( newcost ) );
    normalized = cost/scale-newcost/scale;
    [ md, ed ] = log2( abs( normalized ) );
    [ mc, ec ] = log2( scale );
    md = md*mc;
    ed = ed+ec;
else
    [ md, ed ] = log2( abs( decrease ) );
end
[ ms, es ] = log2( lambda_inner );
[ mg, eg ] = log2( gradnorm );
rho = sign( decrease )*pow2( md*ms/( mg*mg ), ed+es-2*eg );
end

function validateOptions( o )
finite_nonnegative = {'minstepsize', 'tolgradnorm', 'precision_factor', 'verbosity'};
for k = 1:numel( finite_nonnegative )
    value = o.( finite_nonnegative{k} );
    if ~finiteScalar( value ) || value < 0
        error( 'manopt:rar1:InvalidOptions', '%s must be finite and nonnegative.', finite_nonnegative{k} );
    end
end
positive = {'lambda_min', 'lambda_0', 'lambda_max', 'eta_1', 'eta_2', 'gamma_1', 'gamma_2', 'gamma_3'};
for k = 1:numel( positive )
    if ~finiteScalar( o.( positive{k} ) ) || o.( positive{k} ) <= 0
        error( 'manopt:rar1:InvalidOptions', '%s must be finite and positive.', positive{k} );
    end
end
if o.lambda_0 < o.lambda_min || o.lambda_0 > o.lambda_max || ...
        o.eta_1 > o.eta_2 || o.eta_2 >= 1 || o.gamma_1 >= 1 || ...
        o.gamma_2 <= 1 || o.gamma_3 < o.gamma_2
    error( 'manopt:rar1:InvalidOptions', ...
        'Require lambda_min <= lambda_0 <= lambda_max, 0 < eta_1 <= eta_2 < 1, and 0 < gamma_1 < 1 < gamma_2 <= gamma_3.' );
end
validateattributes( o.use_wall_clock, {'logical'}, {'scalar'} );
integer_options = {'maxiter', 'storedepth'};
for k = 1:numel( integer_options )
    value = o.( integer_options{k} );
    if ~isnumeric( value ) || ~isreal( value ) || ~isscalar( value ) || ...
            isnan( value ) || value < 0 || ( isfinite( value ) && value ~= fix( value ) )
        error( 'manopt:rar1:InvalidOptions', '%s must be a nonnegative integer or Inf.', integer_options{k} );
    end
end
if ~isnumeric( o.maxtime ) || ~isreal( o.maxtime ) || ~isscalar( o.maxtime ) || ...
        isnan( o.maxtime ) || o.maxtime < 0
    error( 'manopt:rar1:InvalidOptions', 'maxtime must be nonnegative or Inf.' );
end
end
