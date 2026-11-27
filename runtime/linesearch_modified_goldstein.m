function [ stepsize, newx, newkey, lsstats ] = ...
                  linesearch_modified_goldstein( problem, x, x0, d, f, f0, g0, df0, options, storedb, key )

% function [ stepsize, newx, newkey, lsstats ] = ...
%                   linesearch_modified_goldstein( problem, x, x0, d, f, f0, g0, df0, options, storedb, key )
% Purpose: Selects a step along a descent direction using the modified
%          Goldstein line-search conditions and the manifold retraction.
% Created:     Not recorded
% Last change: 2026.11.27

%   Nov 27, 2026:
%       Removed diagnostic output for the manuscript timing comparison.
%
%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% The direction d must be a descent direction with negative directional
% derivative df0 at x. The Armijo bound uses the current point x, and
% the modified Goldstein bound uses the presmoothing point x0.
%
% The algorithm is invariant under positive scaling of the cost function
% and under offsetting, that is: if the cost function f is replaced by
% 8*f+3 for example, the returned step size will be the same. Furthermore,
% the returned step size is independent of the norm of the search direction
% vector d: only the direction of d is important.
% 
% Below, the step is constructed as alpha*d, and the step size is the norm
% of that vector, thus: stepsize = alpha*norm_d. The step is executed by
% retracting the vector alpha*d from the current point x, giving newx.
%
% This line-search may create and maintain a structure called lsmem inside
% storedb.internal. This gives the linesearch the opportunity to remember
% what happened in the previous calls. This is typically used to make a
% first guess at the step size, based on previous events.
%
% Inputs
%
%  problem : structure holding the description of the optimization problem
%  x : current point on the manifold problem.M
%  x0 : presmoothing point on the manifold problem.M
%  d : tangent descent direction at x
%  f : cost value at x
%  f0 : cost value at x0
%  g0 : Riemannian gradient at x0
%  df0 : directional derivative at x along d
%  options : options structure (see in code for usage)
%  storedb : StoreDB object (handle class: passed by reference) for caching
%  key : key associated to point x in storedb
%
%  options, storedb and key are optional.
%
% Outputs
%
%  stepsize : norm of the vector retracted to reach newx from x.
%  newx : next iterate suggested by the line-search algorithm, such that
%         the retraction at x of the vector alpha*d reaches newx.
%  newkey : key associated to newx in storedb
%  lsstats : statistics about the line-search procedure
%            (stepsize, number of trials etc).
%
% See also: steepestdescent conjugategradient linesearch_adaptive

% This file is part of Manopt: www.manopt.org.
% Original author: Nicolas Boumal, Dec. 30, 2012.
% Contributors: 
% Change log: 
%
%	Sept. 13, 2013 (NB):
%       User control over the parameters of the linesearch via the options
%       ls_contraction_factor, ls_optimism, ls_suff_decr and ls_max_steps.
%       See in code for the effect of those.
% 
%   Sept. 13, 2013 (NB):
%       The automatic direction reversal feature was removed (it triggered
%       when df0 > 0). Direction reversal is a decision that needs to be
%       made by the solver, so it can know about it.
% 
%	Sept. 13, 2013 (NB):
%       The linesearch is now invariant under rescaling of the cost
%       function f. That is, if f is replaced by 8*f (and hence the
%       directional derivatives of f are scaled accordingly), the
%       stepsizes computed will not change.
% 
%   Nov. 7, 2013 (NB):
%       The linesearch is now invariant under rescaling of the search
%       direction d. The meaning of stepsize is also more clear in the
%       comments. Added a parameter ls_initial_stepsize to give users
%       control over the first step size trial.
%
%   April 3, 2015 (NB):
%       Works with the new StoreDB class system.
%
%   April 8, 2015 (NB):
%       Got rid of lsmem input/output: now maintained in storedb.internal.
%
%   Oct. 7, 2016 (NB):
%       Thanks to Wen Huang, a bug was corrected in the logic around
%       lsmem handling. Specifically, lsmem = storedb.internal.lsmem;
%       was erroneously coded as lsmem = storedb.internal;
%
%   Aug. 2, 2018 (NB):
%       Now using storedb.remove() to keep the cache lean.


    % Allow omission of the key, and even of storedb.

    if ~exist( 'key', 'var' )
        if ~exist( 'storedb', 'var' )
            storedb = StoreDB( );
        end
        key = storedb.getNewKey( );
    end

    % Backtracking default parameters. These can be overwritten in the
    % options structure which is passed to the solver.
    default_options.ls_contraction_factor = .5;
    default_options.ls_optimism = 1/.5;
    default_options.ls_suff_decr = 2^-13;
    default_options.ls_max_steps = 50;
    default_options.ls_initial_stepsize = 1;
    
    if ~exist( 'options', 'var' ) || isempty( options )
        options = struct( );
    end
    options = mergeOptions( default_options, options );
    
    contraction_factor = options.ls_contraction_factor;
    optimism = options.ls_optimism;
    suff_decr = options.ls_suff_decr;    % The parameter rho_1 of the modified Goldstein condition.
    rho2 = 1 - suff_decr;
    max_ls_steps = options.ls_max_steps;
    initial_stepsize = options.ls_initial_stepsize;
    
    % Compute the norm of the search direction.
    % This is useful to make the linesearch algorithm invariant under the
    % scaling of d. The rationale is that the important information is the
    % search direction, not the size of that vector. The question of how
    % far we should go is precisely what the linesearch algorithm is
    % supposed to answer: the calling algorithm should not need to care.
    norm_d = problem.M.norm( x, d );      % Norm of the search direction.
    
    % Initialize the trial scaling before consulting the line-search history.
    alpha = NaN;
    
    % Estimate the initial scaling from the previous cost value, following
    % Nocedal and Wright, p. 59.
    if isfield( storedb.internal, 'lsmem' )
        lsmem = storedb.internal.lsmem;
        if isfield( lsmem, 'f0' )
            % Use the cost change and current directional derivative.
            alpha = 2*( f - lsmem.f0 ) / df0;
            % Scale the estimate by the line-search optimism factor.
            alpha = optimism*alpha;
        end
    end
    
    % Use the configured initial step norm if the estimate is unavailable,
    % nonpositive, or too small.
    if isnan( alpha ) || alpha*norm_d <= eps
        alpha = initial_stepsize/norm_d;
    end
    

    % Make the chosen step and compute the cost there.
    newx = problem.M.retr( x, d, alpha );
    newkey = storedb.getNewKey( );
    newf = getCost( problem, newx, storedb, newkey );
    cost_evaluations = 1;
    
    gamma = 1.1;                        % Expansion factor.
    alpha1 = 0;
    alpha2 = Inf;                       % Initial upper bound for alpha.
    
    % Adjust the trial until both the Armijo bound and the modified Goldstein
    % condition of Wen and Goldfarb, eq. (2.13), are satisfied.
    while ( newf > f + suff_decr * alpha * df0 ) || ( newf <= f0 + rho2 * problem.M.inner( x0, g0, problem.M.inv_retr( x0, newx ) ) )
        if ( newf > f + suff_decr * alpha * df0 )
            alpha2 = alpha;
            alpha = ( alpha1 + alpha2 )/2;   % Bisect the current bracket.
        else
            % Raise the lower bound when the modified Goldstein condition fails.
            if ( newf <= f0 + rho2 * problem.M.inner( x0, g0, problem.M.inv_retr( x0, newx ) ) )
                alpha1 = alpha;
                if ( alpha2 < Inf )
                    alpha = ( alpha1 + alpha2 )/2;
                else
                    alpha = alpha * gamma;
                end
            end
        end
        storedb.remove( newkey );              % Discard the rejected trial point's cache.
        newx = problem.M.retr( x, d, alpha );
        newkey = storedb.getNewKey( );
        newf = getCost( problem, newx, storedb, newkey );
        cost_evaluations = cost_evaluations + 1;

        % Stop at the cost-evaluation budget.
        if cost_evaluations >= max_ls_steps
            if options.verbosity >= 2
                fprintf( 'Maximum number of line-search iterations exceeded!\n' );
            end
            break;
        end
    end
    
    % As seen outside this function, stepsize is the size of the vector we
    % retract to make the step from x to newx. Since the step is alpha*d:
    stepsize = alpha * norm_d;

    % Save the current step information for the next line search.
    storedb.internal.lsmem.f0 = f;
    storedb.internal.lsmem.df0 = df0;
    storedb.internal.lsmem.stepsize = stepsize;
    
    % Record line-search statistics.
    lsstats.costevals = cost_evaluations;
    lsstats.stepsize = stepsize;
    lsstats.alpha = alpha;
    
end