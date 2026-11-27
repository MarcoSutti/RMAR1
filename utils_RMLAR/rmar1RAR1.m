function [ x, cost, info, options, state ] = rmar1RAR1( problem, x, options, state )

% function [ x, cost, info, options, state ] = rmar1RAR1( problem, x, options, state )
% Purpose: Performs RAR1 iterations with numerical safeguards and optional
%          cached continuation state for smoothing.
% Created:     Not recorded
% Last change: 2026.11.13

%   Nov 4, 2026:
%       Use stable objective differences when available, retaining small
%       representable updates independently of the objective offset.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Numerical safeguards introduced in the precision study of 2026.09.17.
% Optional state is internal continuation data for one rmar1Smooth call.
% Reuse ONLY with the same problem and returned x; start each smoother with [].
% Existing three-input/four-output calls retain fresh-cache behavior.

    if nargin < 4
        state = [ ];
    end

    M = problem.M;
    stable_costdiff = isfield( problem, 'stable_costdiff' ) && ...
        isa( problem.stable_costdiff, 'function_handle' );
    if ~canGetCost( problem )
        warning( 'manopt:getCost', ...
            'no cost provided. The algorithm will likely abort.' );
    end

    if ~canGetGradient( problem ) && ~canGetApproxGradient( problem )
        warning( 'manopt:getGradient:approx', [ 'No gradient provided.' ...
            'Using an FD approximation instead (slow).\n' ...
            'It may be necessary to increase options.tolgradnorm.\n' ...
            'To disable this warning: ' ...
            'warning(''off'',''manopt:getGradient:approx'')' ] );
        problem.approxgrad = approxgradientFD( problem );
    end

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
    options.audit_precision_stop = false;
    
    timetic = tic( );
    cost_eval = 0;
    grad_eval = 0;

    % Generate a random point if the caller omits the initial point.
    if ~exist( 'x', 'var' ) || isempty( x )
        x = M.rand( );
        X0 = x;
        % MS, 2026.07: Save the randomly generated initial point.
        fileName = [ 'InitialIterate_nh', num2str( size( x.U, 1 ) ), '_K', ...
            num2str( size( x.U, 2 ) ) ];
        fprintf( 'Save initial iterate to matfile.\n' );
        save( fileName, "X0" );
    end

    if isempty( state )
        storedb = StoreDB( options.storedepth );
        key = storedb.getNewKey( );
        [ cost, grad ] = getCostGrad( problem, x, storedb, key );
        gradnorm = M.norm( x, grad );
        cost_eval = cost_eval + 1;
        grad_eval = grad_eval + 1;
    else
        storedb = state.storedb;
        key = state.key;
        cost = state.cost;
        grad = state.grad;
        gradnorm = state.gradnorm;
    end

    lambda_inner = options.lambda_0;

    % iteration counter
    iter = 0;

    % save stats
    stats = savestats( problem, x, storedb, key, options );
    info( 1 ) = stats;
    info( min( 1000, options.maxiter+1 ) ).iter = [ ];

    if options.verbosity >= 2
        fprintf( 'iter\t     cost val\t    grad.norm\t    lambda_inner\n' );
    end

    while true

        if options.verbosity >= 2
            fprintf( '%5d\t%+.16e\t%.8e\t%.3e', ...
                iter, cost, gradnorm, lambda_inner );
        end

        timetic = tic( );

        if isfield( problem, 'coarse_stopfun' )
            if isfield( problem, 'coarse_stopfun_with_gradient' ) && ...
                    isequal( problem.coarse_stopfun, problem.coarse_stopfun_with_gradient )
                target = problem.coarse_stopfun( x, grad );
            else
                target = problem.coarse_stopfun( x );
            end
            if target.criterion_met || ~target.numerical_valid
                break
            end
        end

        [ stop, reason ] = stoppingcriterion( problem, x, options, ...
            info, iter+1 );
        
        if ~stop && ~stable_costdiff && stats.stepsize < options.minstepsize
            stop = true;
            reason = sprintf( [ 'Last stepsize smaller than minimum '  ...
                              'allowed; options.minstepsize = %g.' ], ...
                              options.minstepsize );
        end

        if stop 
            if options.verbosity >= 1
                fprintf( [ '\n' reason '\n' ] );
            end
            break;
        end

        audit_pred = gradnorm^2 / lambda_inner;
        audit_cost_tol = rmar1CostResolution( cost, cost );
        if ~stable_costdiff && isfinite( cost ) && isfinite( lambda_inner ) && lambda_inner > 0 && ...
                isfinite( audit_pred ) && audit_pred >= 0 && audit_pred <= audit_cost_tol
            options.audit_precision_stop = true;
            break
        end
        step = problem.M.lincomb( x, -1/lambda_inner, grad );
        stepnorm = gradnorm /lambda_inner;
        newx = M.retr( x, step );
        newkey = storedb.getNewKey( );
        newcost = getCost( problem, newx, storedb, newkey );
        cost_eval = cost_eval + 1;
        if stable_costdiff && isfinite( newcost )
            [ audit_ared, delta_norm ] = problem.stable_costdiff( x, newx );
            if delta_norm == 0
                storedb.removefirstifdifferent( newkey, key );
                options.audit_precision_stop = true;
                break
            end
        else
            audit_ared = cost-newcost;
        end
        audit_pred = gradnorm^2 / lambda_inner;
        audit_cost_tol = rmar1CostResolution( cost, newcost );
        if ~stable_costdiff && isfinite( cost ) && isfinite( newcost ) && isfinite( lambda_inner ) && lambda_inner > 0 && ...
                isfinite( audit_pred ) && audit_pred > 0 && ...
                isfinite( options.eta_1 ) && options.eta_1 > 0 && ...
                abs( audit_ared ) <= audit_cost_tol && options.eta_1*audit_pred <= audit_cost_tol
            storedb.removefirstifdifferent( newkey, key );
            options.audit_precision_stop = true;
            break
        end
        rho = lambda_inner * audit_ared / gradnorm^2;

        if rho >= options.eta_1
            accept = true;
            rar_str = 'acc';
            storedb.removefirstifdifferent( key, newkey );
            x = newx;
            key = newkey;
            [ cost, grad ] = getCostGrad( problem, x, storedb, key );
            grad_eval = grad_eval + 1;
            gradnorm = M.norm( x, grad );
        else
            accept = false;
            rar_str = 'rej';
            storedb.removefirstifdifferent( newkey, key );
        end

        if rho >= options.eta_2
            rar_str( 4 ) = '-';
            lambda_inner = max( options.lambda_min, options.gamma_2 * lambda_inner );
        elseif rho >= options.eta_1
            rar_str( 4 ) = '-';
            lambda_inner = max( options.lambda_min, options.gamma_1 * lambda_inner );
        else
            rar_str( 4 ) = '+';
            lambda_inner = options.gamma_3 * lambda_inner;
        end

        iter = iter+1;
        storedb.purge( );
        stats = savestats( problem, x, storedb, key, options );

        info( iter+1 ) = stats;

        if options.verbosity >= 2
            fprintf( '   %s\n ', rar_str );
        end
    end

    % Export on every exit, including tolerance and precision stops.
    % No persistent/global state: ownership remains in the smoother call.
    state = struct( 'storedb', storedb, 'key', key, 'cost', cost, ...
        'grad', grad, 'gradnorm', gradnorm );
    info = info( 1:iter+1 );

    if options.verbosity >= 1
        fprintf( 'Total time is %f [s] (excludes statsfun)\n', info( end ).time );
        fprintf( 'nummber of cost evaluation is %d and number of gradient evaluation is %d\n ', cost_eval, grad_eval );
    end

    function [ stats ] = savestats( problem, x, storedb, key, options )
        
        stats.iter = iter;
        stats.cost = cost;
        stats.gradnorm = gradnorm;
        stats.lambda = lambda_inner;

        if iter == 0
            stats.stepsize = NaN;
            stats.time = toc( timetic );
            stats.rho = inf;
            stats.accepted = true;
        else
            stats.stepsize = stepnorm;
            stats.time = toc( timetic )+info( iter ).time;
            stats.rho = rho;
            stats.accepted = accept;
        end
        stats = applyStatsfun( problem, x, storedb, key, options, stats );

    end

end