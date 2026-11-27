function [ X, lambda_out, output, stat ] = rmar1SolveCoarseWithStopWarmStart( ...
    anchor, problem, idx_lev, lambda_in, pre, post, arc_options, pars, stat, hierarchy )

% function [ X, lambda_out, output, stat ] = rmar1SolveCoarseWithStopWarmStart( ...
%     anchor, problem, idx_lev, lambda_in, pre, post, arc_options, pars, stat, hierarchy )
% Purpose: Recursively solves a fixed coarse model until strict model
%          decrease and Riemannian-gradient accuracy (3.12) are
%          satisfied.
% Created:     Not recorded
% Last change: 2026.11.17

%   Nov 17, 2026:
%       Isolated per-level warm starts for new recursive MAR1 solves.
%       Preserve same-model continuation, smoothing, geometry and stopping.

%   Nov 12, 2026:
%       Accept smoother gradients in the fixed-model stopping callback.
%
%   Nov 12, 2026:
%       Reuse fixed-model stopping status at unchanged factor points.
%
%   Nov 12, 2026:
%       Validate the requested accuracy scope before solving.

%   Nov 12, 2026:
%       Reset the adaptive parameter once per fixed-model solve, not per cycle.

%   Oct 26, 2026:
%       Use the Riemannian-gradient criterion and explicit riemannian mode.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% The q=1 accuracy pattern follows CGRV (2021), published (3.7),
% Algorithm 3.1, step 8: recursively minimize the fixed coarse model.
% Here (3.12) tests grad m at the returned point against the norm of the
% total inverse-retraction step at the fixed model anchor.
% Intermediate levels repeat RMAR cycles; the bottom level uses ARC or RAR1.
% ARC's theta is its OWN subproblem parameter, independent of
% pars.coarse_stop.theta_H. Smoothing stops early if this fixed model is
% already sufficiently accurate; its ordinary budgets remain upper bounds.
% No candidate is returned unless both conditions hold. Optional finite
% budgets or a numerical/native stop with an unmet criterion raise an error.
% The opt-in two-level Taylor policy may decline the coarse attempt at a
% local chart exit. It then returns only the anchor sentinel and an explicit
% local_domain_exit flag; no uncertified coarse correction is returned.

pars = rmar1CoarseStopDefaults( pars );
cfg = pars.coarse_stop;
for name = {'max_inner_cycles', 'max_arc_iterations', 'max_rar1_iterations', 'inner_maxtime'}
    if ~isfield( cfg, name{1} )
        cfg.( name{1} ) = Inf;
    end
end
if ~isfield( cfg, 'min_core_rcond' )
    cfg.min_core_rcond = 0;
end
if ~isfield( cfg, 'chart_relative_radius' )
    cfg.chart_relative_radius = Inf;
end
if ~isfield( cfg, 'coarsest_solver' )
    cfg.coarsest_solver = 'RAR1';
end
if ~isfield( cfg, 'rar1_options' )
    cfg.rar1_options = struct( );
end
if ~isfield( cfg, 'chart_failure_policy' )
    cfg.chart_failure_policy = 'reject';
end
cfg.coarsest_solver = upper( char( cfg.coarsest_solver ) );
assert( ismember( cfg.coarsest_solver, {'ARC', 'RAR1'} ), ...
    'CoarseStop:Solver', 'Choose ARC or RAR1 for the coarsest solve.' );
assert( isstruct( cfg.rar1_options ) && isscalar( cfg.rar1_options ), ...
    'CoarseStop:RAR1Options', 'RAR1 options must be a scalar structure.' );
assert( isnumeric( cfg.chart_relative_radius ) && isreal( cfg.chart_relative_radius ) && ...
    isscalar( cfg.chart_relative_radius ) && ( cfg.chart_relative_radius == Inf || ...
    ( isfinite( cfg.chart_relative_radius ) && cfg.chart_relative_radius > 0 && ...
    cfg.chart_relative_radius < 1 ) ), 'CoarseStop:LocalDomain', ...
    'chart_relative_radius must lie in (0,1), or be Inf.' );
assert( ( ischar( cfg.chart_failure_policy ) && isrow( cfg.chart_failure_policy ) ) || ...
    ( isstring( cfg.chart_failure_policy ) && isscalar( cfg.chart_failure_policy ) ), ...
    'CoarseStop:LocalDomainPolicy', 'chart_failure_policy must be reject or taylor.' );
cfg.chart_failure_policy = lower( char( cfg.chart_failure_policy ) );
assert( ismember( cfg.chart_failure_policy, {'reject', 'taylor'} ), ...
    'CoarseStop:LocalDomainPolicy', 'chart_failure_policy must be reject or taylor.' );
if isfinite( cfg.chart_relative_radius ) || strcmp( cfg.chart_failure_policy, 'taylor' )
    assert( idx_lev == 1 && numel( hierarchy ) == 2 && ...
        strcmp( cfg.coarsest_solver, 'RAR1' ) && isfinite( cfg.chart_relative_radius ), ...
        'CoarseStop:LocalDomainPolicy', ...
        'A finite chart or Taylor domain choice requires a two-level RAR1 coarse solve.' );
end
for name = {'max_inner_cycles', 'max_arc_iterations', 'max_rar1_iterations'}
    value = cfg.( name{1} );
    assert( isnumeric( value ) && isreal( value ) && isscalar( value ) && ...
        value > 0 && ( value == Inf || ( isfinite( value ) && value == fix( value ) ) ), ...
        'CoarseStop:Budget', '%s must be a positive integer or Inf.', name{1} );
end
validateattributes( cfg.inner_maxtime, {'numeric'}, {'scalar', 'real', 'positive'} );
validateattributes( cfg.min_core_rcond, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative', '<=', 1} );
pars.coarse_stop = cfg;
assert( rmar1UseAccuracyStop( cfg, idx_lev ), ...
    'CoarseStop:Mode', 'Accuracy stopping is not enabled for this level.' );
assert( strcmp( hierarchy( idx_lev ).pars.retr_type, 'ortho_ao' ), ...
    'CoarseStop:Retraction', 'This experiment supports ortho_ao only.' );
clock_inner = tic;
% One deadline covers the whole recursive solve tree, rather than allowing
% every descendant to start a fresh time budget.
if ~isfield( cfg, 'tree_clock' )
    cfg.tree_clock = tic;
    pars.coarse_stop.tree_clock = cfg.tree_clock;
end
X = anchor;
lambda_out = lambda_in;
lambda_seed = pars.lambda_0;
if idx_lev > 1
    [ lambda_seed, stat ] = rmar1SeedRecursiveSolve( pars, stat, idx_lev, lambda_in );
end
lambda_smooth = pars.lambda_0;
status_point = [ ];
status_cache = [ ];
trace = checkStatus( X );
status = trace;
attempts = 0;
rejects = 0;
iterations = 0;
accepted_iterations = 0;
reason = 'inner_cycle_limit';
info_arc = [ ];
info_rar1 = [ ];
solver = 'RMAR1';
assert( isfield( problem, 'stable_costdiff' ), 'RecursiveWarmStart:StableModels', ...
    'The warm-start variant supports stable-model solves only.' );
cycle_solver = @RMAR1_cycle_stableModelsWarmStart;
if idx_lev == 1
    solver = cfg.coarsest_solver;
end
if pars.verbosity >= 2
    fprintf( 'Coarse start L%d (parent L%d), %s: lambda=%.3e, theta=%.3e, ||grad m||=%.3e.\n', ...
        hierarchy( idx_lev ).lev, hierarchy( idx_lev+1 ).lev, solver, ...
        lambda_in, cfg.theta_H, status.riemannian_gradnorm );
end
if ~status.numerical_valid
    reason = status.failure_reason;
elseif idx_lev == 1 && strcmp( cfg.coarsest_solver, 'RAR1' )
    stat.iter_count_coarsest_lev = stat.iter_count_coarsest_lev + 1;
    % The model's lambda_in stays fixed. Only the RAR1 iteration's lambda_inner
    % adapts, starting from the common lambda_0.
    opts = rmar1RAR1CoarseOptions( lambda_in, pars, cfg );
    lambda_seed = opts.lambda_0;
    rar1_clock = tic;
    [ X, info_rar1, trace, reason ] = rmar1RAR1CoarseSolve( problem, anchor, opts, cfg );
    rar1_seconds = toc( rar1_clock );
    status = trace( end );
    iterations = info_rar1( end ).iter;
    accepted_iterations = sum( [ info_rar1( 2:end ).accepted ] );
    if isfield( stat, 'profile' )
        q = stat.profile( idx_lev );
        q.calls = q.calls + 1;
        q.rar1_iterations = q.rar1_iterations + iterations;
        q.rar1_accepted = q.rar1_accepted + accepted_iterations;
        q.rar1_rejected = q.rar1_rejected + iterations - accepted_iterations;
        q.rar1_seconds = q.rar1_seconds + rar1_seconds;
        elapsed = toc( clock_inner );
        q.inclusive_seconds = q.inclusive_seconds + elapsed;
        q.self_seconds = q.self_seconds + elapsed;
        stat.profile( idx_lev ) = q;
    end
elseif idx_lev == 1
    stat.iter_count_coarsest_lev = stat.iter_count_coarsest_lev + 1;
    opts = arc_options;
    opts.maxiter = cfg.max_arc_iterations;
    opts.tolgradnorm = 0; % Manopt uses a strict < test; disable this stop.
    opts.maxtime = max( 0, cfg.inner_maxtime - toc( cfg.tree_clock ) );
    if isfield( arc_options, 'maxtime' )
        opts.maxtime = min( opts.maxtime, arc_options.maxtime );
    end
    original_stopfun = [ ];
    if isfield( opts, 'stopfun' )
        original_stopfun = opts.stopfun;
    end
    opts.stopfun = @stopARC;
    arc_problem = problem;
    if isfield( problem, 'stable_costdiff' )
        % Pass the direct decrease to ARC so its acceptance ratio does
        % not rely on subtracting separately evaluated model costs.
        arc_problem.costdecrease = problem.stable_costdiff;
    end
    arc_clock = tic;
    [ X, ~, info_arc ] = arc_modified( arc_problem, anchor, opts );
    arc_seconds = toc( arc_clock );
    X = Dirichlet_on_struct( X );
    status = checkStatus( X );
    iterations = info_arc( end ).iter;
    accepted_iterations = sum( [ info_arc( 2:end ).accepted ] );
    status.iteration = iterations;
    if trace( end ).iteration ~= iterations || ~isequaln( trace( end ), status )
        trace( end+1 ) = status;
    end
    if status.criterion_met
        reason = 'criterion_met';
    elseif ~status.numerical_valid
        reason = status.failure_reason;
    elseif iterations >= cfg.max_arc_iterations
        reason = 'arc_iteration_limit';
    elseif toc( cfg.tree_clock ) >= cfg.inner_maxtime || toc( clock_inner ) >= opts.maxtime
        reason = 'inner_time_limit';
    else
        reason = 'arc_native_stop_unmet';
    end
    if isfield( stat, 'profile' )
        q = stat.profile( idx_lev );
        q.calls = q.calls + 1;
        q.arc_seconds = q.arc_seconds + arc_seconds;
        q.arc_iterations = q.arc_iterations + iterations;
        q.arc_accepted = q.arc_accepted + accepted_iterations;
        q.arc_rejected = q.arc_rejected + iterations - accepted_iterations;
        q.arc_hessian_calls = q.arc_hessian_calls + sum( [ info_arc( 2:end ).hessiancalls ] );
        elapsed = toc( clock_inner );
        q.inclusive_seconds = q.inclusive_seconds + elapsed;
        q.self_seconds = q.self_seconds + elapsed;
        stat.profile( idx_lev ) = q;
    end
else
    solver = 'RMAR1';
    % Local to this fixed objective. Fresh child model structures do not
    % inherit the callback: each child wrapper captures its own anchor.
    inner_problem = problem;
    inner_problem.coarse_stopfun = @checkStatus;
    inner_problem.coarse_stopfun_with_gradient = inner_problem.coarse_stopfun;
    lambda_current = lambda_seed;
    while iterations < cfg.max_inner_cycles
        if toc( cfg.tree_clock ) >= cfg.inner_maxtime
            reason = 'inner_time_limit';
            break
        end
        [ X, lambda_out, child, stat ] = cycle_solver( ...
            X, inner_problem, idx_lev, lambda_in, pre, post, arc_options, pars, stat, hierarchy, lambda_current, lambda_smooth );
        lambda_current = lambda_out;
        lambda_smooth = child.smoothing_lambda_out;
        X = Dirichlet_on_struct( X );
        iterations = iterations + 1;
        attempts = attempts + child.local_attempts;
        rejects = rejects + child.local_rejects;
        accepted_iterations = accepted_iterations + child.accepted;
        status = checkStatus( X );
        status.iteration = iterations;
        trace( end+1 ) = status; %#ok<AGROW>
        if pars.verbosity >= 2 && ( iterations == 1 || mod( iterations, 100 ) == 0 )
            fprintf( 'Coarse progress L%d: cycle %d, ||grad m||=%.3e, theta*||s||=%.3e, %.3f s.\n', ...
                hierarchy( idx_lev ).lev, iterations, status.riemannian_gradnorm, status.threshold, toc( clock_inner ) );
        end
        if status.criterion_met
            reason = 'criterion_met';
            break
        elseif ~status.numerical_valid
            reason = status.failure_reason;
            break
        elseif child.precision_limited
            reason = 'cost_resolution';
            if isfield( problem, 'stable_costdiff' )
                reason = 'factor_resolution';
            end
            break
        elseif ~child.accepted
            reason = 'recursive_solver_failed';
            break
        end
    end
end
local_domain_exit = strcmp( reason, 'local_domain_exit' ) && ...
    strcmp( cfg.chart_failure_policy, 'taylor' );
if local_domain_exit
    assert( idx_lev == 1 && numel( hierarchy ) == 2 && strcmp( solver, 'RAR1' ), ...
        'CoarseStop:LocalDomainPolicy', ...
        'The local-domain Taylor policy is supported only for a two-level RAR1 coarse solve.' );
end
met = status.criterion_met && ~local_domain_exit;
chart_score = NaN;
domain_rejections = 0;
if isfinite( cfg.chart_relative_radius ) && strcmp( solver, 'RAR1' )
    [ ~, chart_score ] = rmar1OrthographicLocalDomain( problem.M, anchor, X, cfg.chart_relative_radius );
end
if ~isempty( info_rar1 )
    domain_rejections = info_rar1( end ).domain_rejections;
end
metadata = struct( 'mode', cfg.mode, 'level', hierarchy( idx_lev ).lev, ...
    'parent_level', hierarchy( idx_lev+1 ).lev, 'model_lambda', lambda_in, ...
    'solver', solver, 'iterations', iterations, ...
    'accepted_iterations', accepted_iterations, 'stop_reason', reason, ...
    'returned_candidate', met, 'elapsed_seconds', toc( clock_inner ), ...
    'chart_relative_radius', cfg.chart_relative_radius, 'chart_score', chart_score, ...
    'domain_rejections', domain_rejections );
stat = rmar1RecordCoarseStop( stat, status, metadata, trace );
if pars.verbosity >= 2
    fprintf( 'Coarse end L%d, %s: %s, %d iterations, ||grad m||=%.3e, theta*||s||=%.3e, %.3f s.\n', ...
        metadata.level, solver, reason, iterations, status.riemannian_gradnorm, status.threshold, metadata.elapsed_seconds );
end
output = struct( 'msg', reason, 'level', hierarchy( idx_lev ).lev, ...
    'used_recursive', idx_lev > 1, 'accepted', met, ...
    'precision_limited', ismember( reason, {'cost_resolution', 'factor_resolution'} ), ...
    'lambda_in', lambda_in, 'lambda_seed', lambda_seed, 'lambda_out', lambda_out, ...
    'smoothing_lambda_seed', pars.lambda_0, 'smoothing_lambda_out', lambda_smooth, ...
    'local_attempts', attempts, 'local_rejects', rejects, ...
    'coarse_stop', status, 'info_rar2', info_arc, 'info_rar1', info_rar1, ...
    'local_domain_exit', local_domain_exit );
if local_domain_exit
    % Keep the diagnostics of the last interior point, but discard that
    % point as a correction. The caller must branch on this flag before
    % inverse retraction or prolongation and choose its fine Taylor model.
    X = anchor;
    if pars.verbosity >= 1
        fprintf( [ 'Coarse L%d: local domain exit; no coarse candidate returned. ' ...
            'Selecting the fine-level Taylor model with unchanged lambda=%.3e.\n' ], ...
            metadata.level, lambda_in );
    end
    return
end
if ~met
    error( 'CoarseStop:UnmetCriterion', ...
        [ 'Coarse model on level %d (parent level %d, solver %s) did not ' ...
         'satisfy both stopping conditions: %s. After %d iterations: ' ...
         'decrease=%.17e, Riemannian gradient=%.17e, theta_H*stepnorm=%.17e ' ...
         '(theta_H=%.17e, model_lambda=%.17e, stepnorm=%.17e, ' ...
         'core_rcond=%.17e). No coarse candidate was returned.' ], ...
        metadata.level, metadata.parent_level, solver, reason, iterations, ...
        status.model_decrease, status.riemannian_gradnorm, status.threshold, cfg.theta_H, ...
        lambda_in, status.stepnorm, status.core_rcond );
end

    function [ current ] = checkStatus( Y, rgradient )
        % The objective, anchor and stopping parameters are fixed in this solve.
        if isempty( status_cache ) || ~isequaln( status_point, Y )
            if nargin < 2
                status_cache = rmar1CoarseStopStatus( problem, anchor, Y, cfg.theta_H, cfg.min_core_rcond );
            else
                status_cache = rmar1CoarseStopStatus( problem, anchor, Y, cfg.theta_H, cfg.min_core_rcond, rgradient );
            end
            status_point = Y;
        end
        current = status_cache;
    end

    function [ stop, why ] = stopARC( pb, Y, info, last )
        current = checkStatus( Y );
        current.iteration = info( last ).iter;
        if trace( end ).iteration ~= current.iteration
            trace( end+1 ) = current;
        end
        stop = current.criterion_met || ~current.numerical_valid;
        why = 'Both Riemannian coarse stopping conditions (3.12) are satisfied.';
        if ~current.numerical_valid
            why = current.failure_reason;
        end
        if ~stop && ~isempty( original_stopfun )
            if nargout( original_stopfun ) == 2
                [ stop, why ] = original_stopfun( pb, Y, info, last );
            else
                stop = original_stopfun( pb, Y, info, last );
                why = 'Original ARC stopfun.';
            end
        end
    end
end
