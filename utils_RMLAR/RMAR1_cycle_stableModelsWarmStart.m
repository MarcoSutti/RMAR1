function [ X, lambda_out, output, stat ] = RMAR1_cycle_stableModelsWarmStart( ...
    X, problem_current, idx_lev, lambda_in, ...
    opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, ...
    pars_RMAR1, stat, hierarchy, lambda_current, lambda_smooth_current )

% function [ X, lambda_out, output, stat ] = RMAR1_cycle_stableModelsWarmStart( ...
%     X, problem_current, idx_lev, lambda_in, ...
%     opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, ...
%     pars_RMAR1, stat, hierarchy, lambda_current, lambda_smooth_current )
% Purpose: Performs a recursive RMAR1 cycle using stable coherent coarse
%          models and the selected fixed-budget or accuracy-based stopping
%          policy.
% Created:     2026.09.11
% Last change: 2026.11.17

%   Nov 17, 2026:
%       Isolated per-level warm starts for new recursive MAR1 solves.
%       Preserve same-model continuation, smoothing, geometry and stopping.

%   Nov 12, 2026:
%       Honor intermediate-only accuracy and the fixed coarsest budget.

%   Nov 12, 2026:
%       Start each fixed-model solve at lambda_0; continue only within that solve.

%   Nov 11, 2026:
%       Transfer inherited model terms without changing stopping policies.

%   Nov 6, 2026:
%       Use stable arithmetic for the original coarse models.

%   Nov 4, 2026:
%       Skip unresolved coarse ranks and scale the tangent audit relatively.

%   Oct 27, 2026:
%       Retain ancestor model terms and honor the selected coarse policy.

%   Oct 26, 2026:
%       Dispatch Riemannian-gradient accuracy (3.12) at every coarse return.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble in the RMLAR documentation style.
%       Previous last-change date recorded in this file: 2026.09.16.

% Numerical safeguards introduced in the precision study of 2026.09.17.

%==========================================================================
% Experimental recursively stable RMAR1 cycle, also available for a matched
% fixed-budget coarse-stopping comparator.
% Recursive RMAR1 cycle with per-level warm seeds for new fixed models.
%
% Input:
%   X                       current point on hierarchy level idx_lev
%   problem_current         current physical/coherent optimization problem
%   idx_lev                 hierarchy index of the current level
%   lambda_in               fixed parent-model regularization (diagnostic)
%   opts_rar1_presmooth     RAR1 presmoothing options
%   opts_rar1_postsmooth    RAR1 postsmoothing options
%   options_rar2            RAR2 options on the coarsest level
%   pars_RMAR1              RMAR1 algorithmic parameters
%   stat                    statistics and learned per-level MAR1 parameters
%   hierarchy               multilevel hierarchy
%   lambda_current          optional MAR1 continuation seed for the SAME fixed model
%   lambda_smooth_current   optional smoothing continuation seed for that model
%
% Output:
%   X                       updated point
%   lambda_out              regularization learned on the current level
%   output                  diagnostics for the current recursive call
%   stat                    updated statistics and lambda_level state
%
% New MAR1 solves reuse the learned level parameter with the parent value
% as a lower bound. Explicit continuation on the SAME model is unchanged.
% Smoothing retains its original, separate state and cold-start policy.
% Inherited model corrections and regularizers remain in problem_current.
%
%==========================================================================

pars_RMAR1 = rmar1CoarseStopDefaults( pars_RMAR1 );
if nargin < 11
    lambda_current = pars_RMAR1.lambda_0;
    if idx_lev > 1
        [ lambda_current, stat ] = rmar1SeedRecursiveSolve( pars_RMAR1, stat, idx_lev, lambda_in );
    end
end
if nargin < 12
    lambda_smooth_current = pars_RMAR1.lambda_0;
end
if idx_lev == 1 && strcmp( pars_RMAR1.coarse_stop.mode, 'accuracy' ) && ...
        rmar1UseAccuracyStop( pars_RMAR1.coarse_stop, idx_lev )
    [ X, lambda_out, output, stat ] = rmar1SolveCoarseWithStopWarmStart( ...
        X, problem_current, idx_lev, lambda_in, ...
        opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, ...
        pars_RMAR1, stat, hierarchy );
    return
end

% Optional passive profiling. Each level excludes time in its child calls.

precision_limited = false;
profile_on = isfield( stat, 'profile' );
if profile_on
    profile_call_clock = tic;
    profile_child_seconds = 0;
    stat.profile( idx_lev ).calls = stat.profile( idx_lev ).calls+1;
end

% Coarsest level: ordinary ARC budget, or opt-in fixed-budget RAR1.
if idx_lev == 1

    stat.iter_count_coarsest_lev = stat.iter_count_coarsest_lev + 1;

    if profile_on
        profile_phase_clock = tic;
    end
    fixed_rar1 = isfield( pars_RMAR1, 'coarse_stop' ) && ...
        strcmp( pars_RMAR1.coarse_stop.mode, 'fixed' ) && ...
        isfield( pars_RMAR1.coarse_stop, 'coarsest_solver' ) && ...
        strcmpi( pars_RMAR1.coarse_stop.coarsest_solver, 'RAR1' );
    if fixed_rar1
        cfg = pars_RMAR1.coarse_stop;
        assert( isfield( cfg, 'fixed_coarsest_iterations' ), ...
            'CoarseStop:Budget', 'Supply the ordinary fixed coarsest RAR1 attempt budget.' );
        cfg.max_rar1_iterations = cfg.fixed_coarsest_iterations;
        options_rar1 = rmar1RAR1CoarseOptions( lambda_in, pars_RMAR1, cfg );
        [ X, info_rar1, rar1_trace, rar1_reason ] = ...
            rmar1RAR1CoarseSolve( problem_current, X, options_rar1, cfg );
        rar1_attempts = info_rar1( end ).iter;
        rar1_accepted = sum( [ info_rar1( 2:end ).accepted ] );
        if profile_on
            stat.profile( idx_lev ).rar1_seconds = stat.profile( idx_lev ).rar1_seconds+toc( profile_phase_clock );
            stat.profile( idx_lev ).rar1_iterations = stat.profile( idx_lev ).rar1_iterations+rar1_attempts;
            stat.profile( idx_lev ).rar1_accepted = stat.profile( idx_lev ).rar1_accepted+rar1_accepted;
            stat.profile( idx_lev ).rar1_rejected = stat.profile( idx_lev ).rar1_rejected+rar1_attempts-rar1_accepted;
        end
        if ~ismember( rar1_reason, {'rar1_iteration_limit', 'zero_gradient'} )
            final_status = rar1_trace( end );
            error( 'CoarseStop:RAR1NumericalStop', ...
                [ 'Fixed-budget RAR1 on level %d stopped before normal completion: %s ' ...
                 'after %d attempts (decrease=%.17e, riemannian_gradient=%.17e, core_rcond=%.17e).' ], ...
                hierarchy( idx_lev ).lev, rar1_reason, rar1_attempts, ...
                final_status.model_decrease, final_status.riemannian_gradnorm, final_status.core_rcond );
        end
        output.msg = rar1_reason;
        output.info_rar1 = info_rar1;
        output.info_rar2 = [ ];
        output.coarse_stop = rar1_trace( end );
        output.local_attempts = rar1_attempts;
        output.local_rejects = rar1_attempts-rar1_accepted;
    else
        arc_problem = problem_current;
        if isfield( problem_current, 'stable_costdiff' )
            arc_problem.costdecrease = problem_current.stable_costdiff;
        end
        [ X, ~, info_rar2, ~ ] = arc_modified( ...
            arc_problem, X, options_rar2 );
        if profile_on
            stat.profile( idx_lev ).arc_seconds = stat.profile( idx_lev ).arc_seconds+toc( profile_phase_clock );
            stat.profile( idx_lev ).arc_iterations = stat.profile( idx_lev ).arc_iterations+max( 0, numel( info_rar2 )-1 );
            stat.profile( idx_lev ).arc_accepted = stat.profile( idx_lev ).arc_accepted+sum( [ info_rar2( 2:end ).accepted ] );
            stat.profile( idx_lev ).arc_rejected = stat.profile( idx_lev ).arc_rejected+sum( ~[ info_rar2( 2:end ).accepted ] );
            stat.profile( idx_lev ).arc_hessian_calls = stat.profile( idx_lev ).arc_hessian_calls+sum( [ info_rar2( 2:end ).hessiancalls ] );
        end
        output.msg = 'coarsest level solved with RAR2';
        output.info_rar2 = info_rar2;
    end

    lambda_out = lambda_in;

    output.level = hierarchy( idx_lev ).lev;
    output.used_recursive = false;
    output.accepted = true;
    output.precision_limited = false;
    output.lambda_in = lambda_in;
    output.lambda_out = lambda_out;
    output.smoothing_lambda_seed = lambda_smooth_current;
    output.smoothing_lambda_out = lambda_smooth_current;
    if ~fixed_rar1
        output.local_attempts = 0;
        output.local_rejects = 0;
    end

    if profile_on
        profile_elapsed = toc( profile_call_clock );
        stat.profile( idx_lev ).inclusive_seconds = stat.profile( idx_lev ).inclusive_seconds+profile_elapsed;
        stat.profile( idx_lev ).self_seconds = stat.profile( idx_lev ).self_seconds+profile_elapsed;
    end
    return
end

% Current and next coarser levels.
lev = hierarchy( idx_lev ).lev;
M = problem_current.M;

idx_low = idx_lev - 1;
lev_low = hierarchy( idx_low ).lev;

problem_low = hierarchy( idx_low ).problem;
M_low = problem_low.M;

% Transfer operators.
R_Inj = hierarchy( idx_lev ).R_Inj;
R_FW = hierarchy( idx_lev ).R_FW;
P_FW = hierarchy( idx_lev ).P_FW;

% Adaptive regularization for this fixed-model solve only.
lambda_k = lambda_current;
lambda_smooth = lambda_smooth_current;

lambda_seed = lambda_k;

% Presmoothing on the current problem.
if opts_rar1_presmooth.maxiter > 0

    smooth_options = rmar1SmoothingOptions( opts_rar1_presmooth, pars_RMAR1, lambda_smooth );
    num_pre_steps = opts_rar1_presmooth.maxiter;
    max_pre_attempts = max( 20, 5*num_pre_steps );

    if profile_on
        profile_phase_clock = tic;
    end
    [ X, ~, info_pre ] = rmar1SmoothLYAPStable( ...
        problem_current, ...
        X, ...
        smooth_options, ...
        num_pre_steps, ...
        max_pre_attempts );
    if isfinite( info_pre.lambda_final )
        lambda_smooth = info_pre.lambda_final;
    end
    if profile_on
        stat.profile = rmar1PrecisionProfile( 'smooth', stat.profile, idx_lev, 'pre', info_pre, toc( profile_phase_clock ) );
    end

    X = Dirichlet_on_struct( X );
end

% Do not build and solve another child model after the CURRENT fixed
% objective has already reached its required precision during smoothing.
% A fresh child model drops this callback and gets its own fixed target.
if isfield( problem_current, 'coarse_stopfun' )
    target = problem_current.coarse_stopfun( X );
    if target.criterion_met || ~target.numerical_valid
        lambda_out = lambda_k;
        if isfield( stat, 'lambda_level' ) && numel( stat.lambda_level )>=idx_lev
            stat.lambda_level( idx_lev ) = max( pars_RMAR1.lambda_min, lambda_k );
        end
        output = struct( 'msg', 'Fixed coarse-model stopping criterion reached.', ...
            'level', lev, 'lower_level', lev_low, 'used_recursive', false, ...
            'accepted', target.criterion_met, 'precision_limited', false, ...
            'lambda_in', lambda_in, 'lambda_seed', lambda_seed, 'lambda_out', lambda_out, ...
            'smoothing_lambda_seed', lambda_smooth_current, 'smoothing_lambda_out', lambda_smooth, ...
            'local_attempts', 0, 'local_rejects', 0, 'coarse_stop', target );
        if ~target.numerical_valid
            output.msg = target.failure_reason;
        end
        if profile_on
            elapsed = toc( profile_call_clock );
            stat.profile( idx_lev ).inclusive_seconds = stat.profile( idx_lev ).inclusive_seconds+elapsed;
            stat.profile( idx_lev ).self_seconds = stat.profile( idx_lev ).self_seconds+elapsed;
            stat.profile( idx_lev ).coarse_criterion_stops = ...
                stat.profile( idx_lev ).coarse_criterion_stops+double( target.criterion_met );
            stat.profile( idx_lev ).failed_calls = ...
                stat.profile( idx_lev ).failed_calls+double( ~target.criterion_met );
        end
        return
    end
end

% Quantities at the presmoothed current point.
F = problem_current.cost( X );
G = problem_current.rgrad( X );
norm_G = M.norm( X, G );

% Restriction of point and gradient.
XL_base = getRestriction( R_Inj, X );
coarse_core_rcond = rcond( XL_base.S );
coarse_rank_valid = isfinite( coarse_core_rcond ) && ...
    coarse_core_rcond > max( size( XL_base.U, 1 ), size( XL_base.V, 1 ) )*eps( class( XL_base.S ) );
if ~isfield( stat, 'coarse_rank_skips' )
    stat.coarse_rank_skips = zeros( 1, numel( hierarchy ) );
end
if ~coarse_rank_valid
    stat.coarse_rank_skips( idx_lev ) = stat.coarse_rank_skips( idx_lev )+1;
end

R_G_base = rmar1TransferTangent( X, XL_base, G, P_FW', M_low );

norm_R_G = M_low.norm( XL_base, R_G_base );

% Local adaptive-regularization attempts. Presmoothing is not repeated after
% a rejected parent correction; the coherent model is rebuilt from the same
% presmoothed anchor with the updated lambda_k.
accept = false;
local_reject_count = 0;
local_attempt = 0;

used_recursive = false;
child_output = [ ];

rho = NaN;
pred = NaN;
ared = NaN;
stepnorm = 0;

while ~accept && local_reject_count < pars_RMAR1.max_reject_recursive

    local_attempt = local_attempt + 1;

    XL_anchor = XL_base;
    R_G = R_G_base;

    use_taylor_fallback = false;
    used_recursive = false;
    child_output = [ ];

    % Tangency safeguard for the restricted gradient.
    orthU = norm( R_G.Up' * XL_anchor.U, 'fro' );
    orthV = norm( R_G.Vp' * XL_anchor.V, 'fro' );

    orthU_tolerance = 1e-9*max( 1, norm( R_G.Up, 'fro' ) );
    orthV_tolerance = 1e-9*max( 1, norm( R_G.Vp, 'fro' ) );
    if ( orthU > orthU_tolerance ) || ( orthV > orthV_tolerance )
        error( 'RMAR1Audit:Tangency', 'Restricted gradient: level %d, orthU %.17e, orthV %.17e, normUp %.17e, normVp %.17e, basisU %.17e, basisV %.17e.', hierarchy( idx_lev ).lev, orthU, orthV, norm( R_G.Up, 'fro' ), norm( R_G.Vp, 'fro' ), norm( XL_anchor.U'*XL_anchor.U-eye( size( XL_anchor.U, 2 ) ), 'fro' ), norm( XL_anchor.V'*XL_anchor.V-eye( size( XL_anchor.V, 2 ) ), 'fro' ) );
    end

    if coarse_rank_valid && norm_R_G >= pars_RMAR1.kappa_H * norm_G && ...
            norm_R_G > pars_RMAR1.tol_coarse_gradient

        used_recursive = true;

        % Use the physical reference; the full current gradient supplies
        % inherited contributions through the new coherence correction.
        problem_low_approximation = problem_low;

        % First-order coherent lower-level model.
        [ problem_low_model, psi_low, ~, psi_low_decrease ] = buildCoarseModelStable( ...
            XL_anchor, R_G, lambda_k, problem_low_approximation );

        XL_start = XL_anchor;
        XL_star = XL_start;

        % Apply gamma on every recursive transition whose child is not
        % the coarsest level. The coarsest level is solved once by RAR2.
        if idx_low == 1
            num_child_cycles = 1;
        else
            num_child_cycles = pars_RMAR1.gamma;
        end

        num_child_accepted = 0;
        child_failed = false;

        % Optional coarse-accuracy experiment: solve this fixed stable model
        % to (3.12), including its descendants, instead of a gamma budget.
        audit_coarse_stop = isfield( pars_RMAR1, 'coarse_stop' );
        use_accuracy_stop = audit_coarse_stop && ...
            strcmp( pars_RMAR1.coarse_stop.mode, 'accuracy' ) && ...
            rmar1UseAccuracyStop( pars_RMAR1.coarse_stop, idx_low );
        if audit_coarse_stop
            coarse_solver_clock = tic;
        end
        if use_accuracy_stop
            if profile_on
                profile_child_clock = tic;
            end
            [ XL_star, ~, child_output, stat ] = rmar1SolveCoarseWithStopWarmStart( ...
                XL_anchor, problem_low_model, idx_low, lambda_k, ...
                opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, ...
                pars_RMAR1, stat, hierarchy );
            if profile_on
                profile_child_seconds = profile_child_seconds+toc( profile_child_clock );
            end
            num_child_accepted = double( child_output.accepted );
            child_failed = ~child_output.accepted;
        else
        lambda_child = pars_RMAR1.lambda_0;
        if idx_low > 1
            [ lambda_child, stat ] = rmar1SeedRecursiveSolve( pars_RMAR1, stat, idx_low, lambda_k );
        end
        lambda_smooth_child = pars_RMAR1.lambda_0;
        for icyc = 1:num_child_cycles

            if profile_on
                profile_child_clock = tic;
            end
            [ XL_star, lambda_child, child_output, stat ] = RMAR1_cycle_stableModelsWarmStart( ...
                XL_star, ...
                problem_low_model, ...
                idx_low, ...
                lambda_k, ...
                opts_rar1_presmooth, ...
                opts_rar1_postsmooth, ...
                options_rar2, ...
                pars_RMAR1, ...
                stat, ...
                hierarchy, lambda_child, lambda_smooth_child );
            lambda_smooth_child = child_output.smoothing_lambda_out;
            if profile_on
                profile_child_seconds = profile_child_seconds+toc( profile_child_clock );
            end

            if ~child_output.accepted
                child_failed = true;
                break
            end

            num_child_accepted = num_child_accepted + 1;
        end
        if audit_coarse_stop
            stat = rmar1AuditFixedCoarseStop( stat, problem_low_model, ...
                XL_anchor, XL_star, idx_low, lambda_k, icyc, ...
                num_child_accepted, child_output, hierarchy, ...
                pars_RMAR1.coarse_stop, toc( coarse_solver_clock ) );
        end
        end

        % Complete failure of the first child cycle: reject this parent
        % attempt using only the current solve's parameter update.
        if child_failed && num_child_accepted == 0 && ...
                ~child_output.precision_limited && ~use_accuracy_stop

            if profile_on
                stat.profile( idx_lev ).child_failed_attempts = stat.profile( idx_lev ).child_failed_attempts+1;
            end
            accept = false;
            local_reject_count = local_reject_count + 1;

            rho = NaN;
            pred = 0;
            ared = 0;
            stepnorm = 0;

            lambda_new = pars_RMAR1.gamma_3 * lambda_k;

            lambda_k = max( pars_RMAR1.lambda_min, lambda_new );
            continue
        end

        % Lower-level correction and prolongation.
        XL_star = Dirichlet_on_struct( XL_star );
        SL = M_low.inv_retr( XL_anchor, XL_star );

        S = rmar1TransferTangent( XL_anchor, X, SL, P_FW, M );

        % Coarse prediction and descent check.
        psi_anchor = psi_low( XL_anchor );
        psi_trial = psi_low( XL_star );
        % Use the direct unregularized decrease for the prediction;
        % subtracting psi_anchor and psi_trial can lose a small descent.
        % buildCoarseModelStable supplies rmar1CoherentStableDecrease
        % with zero new regularization for this physical coarse base.
        [ pred, delta_norm_low ] = psi_low_decrease( XL_anchor, XL_star );

        if ~isfinite( pred ) || pred <= 0 || ...
                delta_norm_low <= 8*eps*norm( XL_anchor.S, 'fro' )
            use_taylor_fallback = true;
        else
            df0_coarse = M.inner( X, G, S );

            if ~isfinite( df0_coarse )
                use_taylor_fallback = true;
            end
        end

    else
        use_taylor_fallback = true;
    end

    % Taylor fallback.
    if use_taylor_fallback
        used_recursive = false;
        S = M.lincomb( X, -1/lambda_k, G );
        pred = ( 1/lambda_k ) * norm_G^2;
        if ~isfinite( pred ) || pred <= 0
            precision_limited = true;
            ared = 0;
            rho = NaN;
            stepnorm = 0;
            break
        end
    end

    % Globalization and acceptance on the current level.
    if used_recursive

        stepnorm = M.norm( X, S );

        Xtrial = M.retr( X, S );
        newF = problem_current.cost( Xtrial );

        [ ared, delta_norm ] = problem_current.stable_costdiff( X, Xtrial );
        if delta_norm <= 8*eps*norm( X.S, 'fro' )
            precision_limited = true;
            rho = NaN;
            stepnorm = 0;
            break
        end
        rho = ared / pred;

        if rho >= pars_RMAR1.eta_1
            accept = true;
            X = Xtrial;
        else
            accept = false;
            local_reject_count = local_reject_count + 1;
        end

        if rho >= pars_RMAR1.eta_2
            lambda_k = max( ...
                pars_RMAR1.lambda_min, ...
                pars_RMAR1.gamma_2 * lambda_k );
        elseif rho >= pars_RMAR1.eta_1
            lambda_k = max( ...
                pars_RMAR1.lambda_min, ...
                pars_RMAR1.gamma_1 * lambda_k );
        else
            lambda_k = pars_RMAR1.gamma_3 * lambda_k;
        end

    else

        stepnorm = M.norm( X, S );
        Xtrial = M.retr( X, S );
        newF = problem_current.cost( Xtrial );

        [ ared, delta_norm ] = problem_current.stable_costdiff( X, Xtrial );
        if delta_norm <= 8*eps*norm( X.S, 'fro' )
            precision_limited = true;
            rho = NaN;
            stepnorm = 0;
            break
        end
        rho = ared / pred;

        if rho >= pars_RMAR1.eta_1
            accept = true;
            X = Xtrial;
        else
            accept = false;
            local_reject_count = local_reject_count + 1;
        end

        if rho >= pars_RMAR1.eta_2
            lambda_k = max( ...
                pars_RMAR1.lambda_min, ...
                pars_RMAR1.gamma_2 * lambda_k );
        elseif rho >= pars_RMAR1.eta_1
            lambda_k = max( ...
                pars_RMAR1.lambda_min, ...
                pars_RMAR1.gamma_1 * lambda_k );
        else
            lambda_k = pars_RMAR1.gamma_3 * lambda_k;
        end
    end

    % Postsmoothing is applied only after an accepted recursive step.
    target_reached = false;
    if accept && isfield( problem_current, 'coarse_stopfun' )
        target = problem_current.coarse_stopfun( X );
        target_reached = target.criterion_met || ~target.numerical_valid;
    end
    if used_recursive && accept && ~target_reached && opts_rar1_postsmooth.maxiter > 0

        % Preserve the corrected accepted-step postsmoothing semantics.
        smooth_options = rmar1SmoothingOptions( opts_rar1_postsmooth, pars_RMAR1, lambda_smooth );
        num_post_steps = opts_rar1_postsmooth.maxiter;
        max_post_attempts = max( 20, 5*num_post_steps );
        if profile_on
            profile_phase_clock = tic;
        end
        [ X, ~, info_post ] = rmar1SmoothLYAPStable( ...
            problem_current, ...
            X, ...
            smooth_options, num_post_steps, max_post_attempts );
        if isfinite( info_post.lambda_final )
            lambda_smooth = info_post.lambda_final;
        end
        if profile_on
            stat.profile = rmar1PrecisionProfile( 'smooth', stat.profile, idx_lev, 'post', info_post, toc( profile_phase_clock ) );
        end

        X = Dirichlet_on_struct( X );
    end
end

% Record the last MAR1 value for a subsequent new solve on this level.
if isfield( stat, 'lambda_level' ) && ...
        numel( stat.lambda_level ) >= idx_lev

    stat.lambda_level( idx_lev ) = max( ...
        pars_RMAR1.lambda_min, lambda_k );
end

% Outputs.
if precision_limited
    output.msg = 'Local model reached cost resolution; not a rejected correction.';
elseif ~accept
    output.msg = sprintf( ...
        'Maximum number of rejected attempts reached on level %d', ...
        lev );
else
    output.msg = sprintf( ...
        'RMAR1 cycle completed on level %d', ...
        lev );
end

lambda_out = lambda_k;

output.model_construction = 'physical_coarse_base';
output.level = lev;
output.lower_level = lev_low;
output.used_recursive = used_recursive;
output.accepted = accept;
output.precision_limited = precision_limited;
output.rho = rho;
output.pred = pred;
output.ared = ared;
output.lambda_in = lambda_in;
output.lambda_seed = lambda_seed;
output.lambda_out = lambda_out;
output.smoothing_lambda_seed = lambda_smooth_current;
output.smoothing_lambda_out = lambda_smooth;
output.stepnorm = stepnorm;
output.local_attempts = local_attempt;
output.local_rejects = local_reject_count;

if ~isempty( child_output )
    output.child = child_output;
end

if profile_on
    profile_elapsed = toc( profile_call_clock );
    stat.profile( idx_lev ).inclusive_seconds = stat.profile( idx_lev ).inclusive_seconds+profile_elapsed;
    stat.profile( idx_lev ).self_seconds = stat.profile( idx_lev ).self_seconds+profile_elapsed-profile_child_seconds;
    stat.profile( idx_lev ).attempts = stat.profile( idx_lev ).attempts+local_attempt;
    stat.profile( idx_lev ).rejected = stat.profile( idx_lev ).rejected+local_reject_count;
    stat.profile( idx_lev ).recursive_accepted = stat.profile( idx_lev ).recursive_accepted+( accept && used_recursive );
    stat.profile( idx_lev ).taylor_accepted = stat.profile( idx_lev ).taylor_accepted+( accept && ~used_recursive );
    stat.profile( idx_lev ).failed_calls = stat.profile( idx_lev ).failed_calls+( ~accept && ~precision_limited );
    stat.profile( idx_lev ).precision_stops = stat.profile( idx_lev ).precision_stops+precision_limited;
end

end
