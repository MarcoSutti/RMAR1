function [ X, info, trace, reason ] = rmar1RAR1CoarseSolve( problem, anchor, options, cfg )

% function [ X, info, trace, reason ] = rmar1RAR1CoarseSolve( problem, anchor, options, cfg )
% Purpose: Solves one fixed coarse objective with RAR1 under an attempt
%          budget or Riemannian-gradient accuracy criterion (3.12).
% Created:     Not recorded
% Last change: 2026.11.13

%   Nov 12, 2026:
%       Reuse stopping status on rejection and accepted-point gradients.
%
%   Nov 4, 2026:
%       Reject reported Allen-Cahn stable-difference overflow as a trial failure.

%   Oct 26, 2026:
%       Use the Riemannian-gradient criterion and explicit riemannian mode.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% The regularization already present in problem is never changed here.
% lambda_inner is the independent RAR1 parameter for its local gradient steps.
% The accuracy test uses grad m(X) at the current coarse point and the
% total step R_anchor^{-1}(X). Histories grow dynamically, allowing infinite budgets.
% An unmet diagnostic/numerical stop returns its reason for the caller to
% raise an error; it never certifies the current point.
% cfg.mode='accuracy' (the default) stops on both conditions of (3.12).
% cfg.mode='fixed' uses max_rar1_iterations as an ordinary attempt budget;
% its accuracy status is diagnostic and does not terminate the iteration.
% An optional fixed-anchor local chart guard rejects exterior trials before
% evaluating their objective or gradient. Such trials only increase lambda_inner;
% the model regularization and the required accuracy remain unchanged.
% chart_failure_policy='taylor' instead ends this coarse attempt on its
% first exterior trial, so the two-level caller can select its Taylor model.

if nargin < 3 || isempty( options )
    options = struct( );
end
assert( isstruct( options ) && isscalar( options ), ...
    'CoarseStop:RAR1Options', 'RAR1 options must be a scalar structure.' );
assert( ~isfield( options, 'stopfun' ) && ~isfield( options, 'statsfun' ), ...
    'CoarseStop:RAR1Callback', ...
    'Coarsest RAR1 does not support stopfun or statsfun callbacks.' );
assert( isfield( problem, 'stable_costdiff' ) && ...
    isa( problem.stable_costdiff, 'function_handle' ), ...
    'CoarseStop:RAR1Decrease', 'Coarsest RAR1 requires stable_costdiff.' );

% Same algorithmic defaults as rmar1RAR1. The caller can supply the RMAR
% parameters and an initial lambda_inner without altering the fixed coarse model.
defaults = struct( 'lambda_min', 1e-10, 'lambda_0', 1, 'eta_1', 0.1, ...
    'eta_2', 0.9, 'gamma_1', 0.1, 'gamma_2', 0.05, 'gamma_3', 2, 'storedepth', 2, 'verbosity', 0 );
assert( all( ismember( fieldnames( options ), fieldnames( defaults ) ) ), ...
    'CoarseStop:RAR1Options', 'Unknown RAR1 option: use the coarse-stop settings for budgets.' );
names = fieldnames( defaults );
for k = 1:numel( names )
    if ~isfield( options, names{k} )
        options.( names{k} ) = defaults.( names{k} );
    end
end
validateattributes( options.lambda_0, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( options.lambda_min, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( options.eta_1, {'numeric'}, {'scalar', 'real', 'finite', 'positive', '<', 1} );
validateattributes( options.eta_2, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>=', options.eta_1, '<', 1} );
validateattributes( options.gamma_2, {'numeric'}, {'scalar', 'real', 'finite', 'positive', '<=', options.gamma_1} );
validateattributes( options.gamma_1, {'numeric'}, {'scalar', 'real', 'finite', 'positive', '<', 1} );
validateattributes( options.gamma_3, {'numeric'}, {'scalar', 'real', 'finite', '>', 1} );
validateattributes( options.storedepth, {'numeric'}, {'scalar', 'real', 'integer', 'positive'} );
validateattributes( options.verbosity, {'numeric'}, {'scalar', 'real', 'finite', 'integer', 'nonnegative'} );
if ~isfield( cfg, 'mode' )
    cfg.mode = 'accuracy';
end
assert( ( ischar( cfg.mode ) && isrow( cfg.mode ) ) || ...
    ( isstring( cfg.mode ) && isscalar( cfg.mode ) ), ...
    'CoarseStop:Mode', 'RAR1 coarse mode must be fixed or accuracy.' );
cfg.mode = lower( char( cfg.mode ) );
assert( ismember( cfg.mode, {'fixed', 'accuracy'} ), ...
    'CoarseStop:Mode', 'RAR1 coarse mode must be fixed or accuracy.' );
stop_on_accuracy = strcmp( cfg.mode, 'accuracy' );
if ~isfield( cfg, 'max_rar1_iterations' )
    cfg.max_rar1_iterations = Inf;
end
if ~isfield( cfg, 'inner_maxtime' )
    cfg.inner_maxtime = Inf;
end
if ~isfield( cfg, 'min_core_rcond' )
    cfg.min_core_rcond = 0;
end
if ~isfield( cfg, 'chart_relative_radius' )
    cfg.chart_relative_radius = Inf;
end
if ~isfield( cfg, 'chart_failure_policy' )
    cfg.chart_failure_policy = 'reject';
end
if ~isfield( cfg, 'tree_clock' )
    cfg.tree_clock = tic;
end
budget = cfg.max_rar1_iterations;
assert( isnumeric( budget ) && isreal( budget ) && isscalar( budget ) && ...
    budget > 0 && ( budget == Inf || ( isfinite( budget ) && budget == fix( budget ) ) ), ...
    'CoarseStop:Budget', 'max_rar1_iterations must be a positive integer or Inf.' );
validateattributes( cfg.inner_maxtime, {'numeric'}, {'scalar', 'real', 'positive'} );
validateattributes( cfg.min_core_rcond, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative', '<=', 1} );
assert( isnumeric( cfg.chart_relative_radius ) && isreal( cfg.chart_relative_radius ) && ...
    isscalar( cfg.chart_relative_radius ) && ( cfg.chart_relative_radius == Inf || ...
    ( isfinite( cfg.chart_relative_radius ) && cfg.chart_relative_radius > 0 && ...
    cfg.chart_relative_radius < 1 ) ), 'CoarseStop:LocalDomain', ...
    'chart_relative_radius must lie in (0,1), or be Inf.' );
chart_enabled = isfinite( cfg.chart_relative_radius );
assert( ( ischar( cfg.chart_failure_policy ) && isrow( cfg.chart_failure_policy ) ) || ...
    ( isstring( cfg.chart_failure_policy ) && isscalar( cfg.chart_failure_policy ) ), ...
    'CoarseStop:LocalDomainPolicy', 'chart_failure_policy must be reject or taylor.' );
cfg.chart_failure_policy = lower( char( cfg.chart_failure_policy ) );
assert( ismember( cfg.chart_failure_policy, {'reject', 'taylor'} ), ...
    'CoarseStop:LocalDomainPolicy', 'chart_failure_policy must be reject or taylor.' );
stop_on_domain_exit = chart_enabled && strcmp( cfg.chart_failure_policy, 'taylor' );

M = problem.M;
clock_inner = tic;
X = anchor;
lambda_inner = options.lambda_0;
iterations = 0;
domain_rejected = false;
domain_score = 0;
domain_rejections = 0;
status = rmar1CoarseStopStatus( problem, anchor, X, cfg.theta_H, cfg.min_core_rcond );
trace = status;
cost = status.cost;
gradnorm = status.riemannian_gradnorm;
info = iterationInfo( NaN, Inf, true );
reason = '';
if ~status.numerical_valid
    reason = status.failure_reason;
    return
end

storedb = StoreDB( options.storedepth );
key = storedb.getNewKey( );
[ cost, grad ] = getCostGrad( problem, X, storedb, key );
gradnorm = M.norm( X, grad );
info( 1 ) = iterationInfo( NaN, Inf, true );
if options.verbosity >= 2
    if chart_enabled
        fprintf( 'Coarsest RAR1: attempt  ||grad m||    lambda_inner         ||gR||        theta*||s||   ratio       elapsed(s)  domain_rej  trial_score\n' );
        if stop_on_domain_exit
            fprintf( '  Fixed-anchor chart: relative block score <= %g; first exterior trial ends this coarse attempt (Taylor policy).\n', ...
                cfg.chart_relative_radius );
        else
            fprintf( '  Fixed-anchor chart: relative block score <= %g; exterior trials increase inner lambda_inner.\n', ...
                cfg.chart_relative_radius );
        end
    else
        fprintf( 'Coarsest RAR1: attempt  ||grad m||    lambda_inner         ||gR||        theta*||s||   ratio       elapsed(s)\n' );
    end
    if stop_on_accuracy
        fprintf( '  Accuracy (3.12) is reached when ratio = ||grad m(X)||/(theta*||s||) <= 1, with strict model decrease.\n' );
    else
        fprintf( '  Fixed budget: %g RAR1 attempts; the Riemannian accuracy status is diagnostic only.\n', budget );
    end
    printIteration( );
end
progress_clock = tic;
while true
    if stop_on_accuracy && status.criterion_met   % MS: Stopping condition (3.12).
        reason = 'criterion_met';
        break
    elseif ~status.numerical_valid
        reason = status.failure_reason;
        break
    elseif iterations >= budget
        reason = 'rar1_iteration_limit';
        break
    elseif toc( cfg.tree_clock ) >= cfg.inner_maxtime
        reason = 'inner_time_limit';
        break
    elseif ~isfinite( cost ) || ~isfinite( gradnorm ) || ~finiteTangent( grad )
        reason = 'nonfinite_model';
        break
    elseif gradnorm == 0
        if stop_on_accuracy
            reason = 'zero_gradient_unmet';
        else
            reason = 'zero_gradient';
        end
        break
    elseif ~isfinite( lambda_inner ) || lambda_inner <= 0
        reason = 'nonfinite_regularization';
        break
    end

    prediction = gradnorm^2/lambda_inner;
    stepnorm = gradnorm/lambda_inner;
    if ~isfinite( prediction ) || prediction <= 0 || ~isfinite( stepnorm )
        reason = 'nonfinite_prediction';
        break
    end
    step = M.lincomb( X, -1/lambda_inner, grad );
    if ~finiteTangent( step )
        reason = 'nonfinite_step';
        break
    end
    trial = Dirichlet_on_struct( M.retr( X, step ) );
    iterations = iterations+1;
    rho = NaN;
    accepted = false;
    numerical_reason = '';
    domain_rejected = false;
    domain_score = NaN;
    if chart_enabled && finitePoint( trial )
        [ inside_chart, domain_score ] = rmar1OrthographicLocalDomain( ...
            M, anchor, trial, cfg.chart_relative_radius );
        domain_rejected = ~inside_chart;
    end
    if ~finitePoint( trial )
        numerical_reason = 'nonfinite_trial_point';
    elseif domain_rejected
        % Do not evaluate either the fixed model or its derivatives outside
        % its chosen chart. The ordinary RAR1 rejection update adapts lambda_inner.
        rho = -Inf;
        domain_rejections = domain_rejections+1;
    else
        % Stable model differences preserve the standard RAR1 ratio without
        % imposing a stopping threshold based on cancellation of costs.
        % For coherent models, rmar1CoherentStableDecrease includes the
        % fixed model regularizer here; lambda_inner controls the RAR1 step
        % and is separate from that model regularization.
        try
            [ decrease, delta_norm ] = problem.stable_costdiff( X, trial );
        catch failure
            if finiteDifferenceFailure( failure )
                decrease = NaN;
                delta_norm = NaN;
            else
                rethrow( failure )
            end
        end
        if ~isfinite( decrease ) || ~isfinite( delta_norm )
            numerical_reason = 'nonfinite_model_decrease';
        elseif delta_norm <= 8*eps*norm( X.S, 'fro' )
            numerical_reason = 'factor_resolution';
        else
            rho = decrease/prediction;
            if ~isfinite( rho )
                numerical_reason = 'nonfinite_ratio';
            elseif rho >= options.eta_1
                trial_key = storedb.getNewKey( );
                try
                    [ trial_cost, trial_grad ] = getCostGrad( problem, trial, storedb, trial_key );
                catch failure
                    if finiteDifferenceFailure( failure )
                        trial_cost = NaN;
                        trial_grad = grad;
                    else
                        rethrow( failure )
                    end
                end
                trial_gradnorm = M.norm( trial, trial_grad );
                if ~isfinite( trial_cost ) || ~isfinite( trial_gradnorm ) || ...
                        ~finiteTangent( trial_grad )
                    storedb.removefirstifdifferent( trial_key, key );
                    numerical_reason = 'nonfinite_trial_model';
                else
                    storedb.removefirstifdifferent( key, trial_key );
                    X = trial;
                    key = trial_key;
                    cost = trial_cost;
                    grad = trial_grad;
                    gradnorm = trial_gradnorm;
                    accepted = true;
                end
            end
        end
    end

    if isempty( numerical_reason )
        if rho >= options.eta_2
            lambda_inner = max( options.lambda_min, options.gamma_2*lambda_inner );
        elseif rho >= options.eta_1
            lambda_inner = max( options.lambda_min, options.gamma_1*lambda_inner );
        else
            lambda_inner = options.gamma_3*lambda_inner;
        end
        storedb.purge( );
    end
    if accepted
        status = rmar1CoarseStopStatus( problem, anchor, X, cfg.theta_H, cfg.min_core_rcond, grad );
    end
    status.iteration = iterations;
    trace( end+1 ) = status; %#ok<AGROW>
    info( end+1 ) = iterationInfo( stepnorm, rho, accepted ); %#ok<AGROW>
    if options.verbosity >= 2 && ( iterations <= 5 || mod( iterations, 100 ) == 0 || ...
            status.criterion_met || toc( progress_clock ) >= 5 || ...
            ( domain_rejected && stop_on_domain_exit ) )
        printIteration( );
        progress_clock = tic;
    end
    if ~isempty( numerical_reason )
        reason = numerical_reason;
        break
    elseif domain_rejected && stop_on_domain_exit
        reason = 'local_domain_exit';
        break
    end
end
if options.verbosity >= 1
    fprintf( 'Coarsest RAR1: %s after %d attempts (%.3f s).\n', reason, iterations, toc( clock_inner ) );
    if chart_enabled
        fprintf( '  Fixed-anchor chart rejected %d trial points.\n', domain_rejections );
    end
end

    function printIteration( )
        if chart_enabled
            fprintf( '  %7d  %.3e  %.3e  %.3e  %.3e  %.3e  %.1f  %10d  %.3e\n', ...
                iterations, gradnorm, lambda_inner, status.riemannian_gradnorm, status.threshold, ...
                status.riemannian_gradnorm/status.threshold, toc( clock_inner ), ...
                domain_rejections, domain_score );
        else
            fprintf( '  %7d  %.3e  %.3e  %.3e  %.3e  %.3e  %.1f\n', ...
                iterations, gradnorm, lambda_inner, status.riemannian_gradnorm, status.threshold, ...
                status.riemannian_gradnorm/status.threshold, toc( clock_inner ) );
        end
    end
    function [ row ] = iterationInfo( stepnorm, rho, accepted )
        row = struct( 'iter', iterations, 'cost', cost, 'gradnorm', gradnorm, ...
            'lambda', lambda_inner, 'stepsize', stepnorm, 'rho', rho, ...
            'accepted', accepted, 'time', toc( clock_inner ), ...
            'domain_rejected', domain_rejected, 'domain_score', domain_score, ...
            'domain_rejections', domain_rejections );
    end
end

function [ yes ] = finitePoint( X )
yes = all( isfinite( X.U( : ) ) ) && all( isfinite( X.S( : ) ) ) && all( isfinite( X.V( : ) ) );
end

function [ yes ] = finiteTangent( Z )
yes = all( isfinite( Z.M( : ) ) ) && all( isfinite( Z.Up( : ) ) ) && all( isfinite( Z.Vp( : ) ) );
end

function [ yes ] = finiteDifferenceFailure( failure )
% These existing stable helpers explicitly report numerical overflow. Other
% exceptions remain errors rather than being hidden as a numerical stop.
yes = ismember( failure.identifier, ...
    {'StableCoherent:Finite', 'StableDecrease:Finite', 'NPDEStableDecrease:Finite', ...
     'AllenCahnStableDecrease:Finite', ...
     'VariableDiffusionStableDecrease:Finite', 'PlateBendingStableDecrease:Finite'} );
end
