function [ Xh, stat, outer, diagnostics, output ] = runRMAR1CoarseStartBenchmark( ...
    X0, hierarchy, opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, pars_RMAR1, run_options )

% function [ Xh, stat, outer, diagnostics, output ] = runRMAR1CoarseStartBenchmark( ...
%     X0, hierarchy, opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, pars_RMAR1, run_options )
% Purpose: Runs the RMAR1 coarse-start benchmark from the supplied initial
%          point and records outer histories and ordinary solver statistics.
% Created:     Not recorded
% Last change: 2026.11.14

%   Nov 12, 2026:
%       Select accuracy stopping by coarse level.

%   Nov 11, 2026:
%       Identify inherited coarse-model construction in solver metadata.

%   Nov 6, 2026:
%       Use stable arithmetic for the original coarse models.
%       Optionally record extreme singular values of every outer iterate.

%   Oct 27, 2026:
%       Use fixed coarse budgets by default; retain explicit accuracy solves.

%   Oct 26, 2026:
%       Dispatch explicit Riemannian-gradient accuracy mode (3.12).

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% The loop is based on the 2026.09.18 coarse-start implementation.
% The solver timer includes the initial stopping test and outer iterations.
% Optionally retain the fine-level gradient after every accepted smoother step.
% The precision mesh studies use a fine-grid Taylor step when the coarse
% accuracy solve reaches factor or cost resolution.

if nargin < 7
    run_options = struct( );
end
pars_RMAR1 = rmar1CoarseStopDefaults( pars_RMAR1 );
record_smoothing_trace = isfield( run_options, 'record_smoothing_trace' ) && ...
    run_options.record_smoothing_trace;
record_singular_values = isfield( run_options, 'record_singular_values' ) && ...
    run_options.record_singular_values;
coarse_precision_fallback = isfield( run_options, 'coarse_precision_fallback' ) && ...
    run_options.coarse_precision_fallback;
num_levels = numel( hierarchy );
idx_F = num_levels;
idx_H = idx_F-1;
assert( idx_H>=1, 'At least two levels are required.' );
pb_F = hierarchy( idx_F ).problem;
pb_H = hierarchy( idx_H ).problem;
stat = initializeRMAR1Stats( hierarchy( idx_F ).lev );
if coarse_precision_fallback
    stat.coarse_precision_fallback_cycles = [ ];
end
stat.lambda_level = pars_RMAR1.lambda_0*ones( 1, num_levels );
stat.profile = rmar1PrecisionProfile( 'init', hierarchy );
R_Inj = hierarchy( idx_F ).R_Inj;
R_FW = hierarchy( idx_F ).R_FW;
P_FW = hierarchy( idx_F ).P_FW;
Xh = X0;
iter = 0;
audit_outer_precision = false;
lambda_k = pars_RMAR1.lambda_0;
lambda_smooth = pars_RMAR1.lambda_0;
reject_count = 0;
stat.parent_diag.columns = {'lambda_start', 'model_lambda', 'direction_norm', ...
    'minus_g_dot_direction', 'trial_lambda', 'alpha_trial', 'rho_trial', ...
    'applied_tangent_norm', 'attempts', 'rejections', 'recursive_accepted'};
stat.parent_diag.values = zeros( 0, 11 );
stat.phases.names = {'start', 'after_pre', 'after_correction', 'after_post'};
stat.phases.cost = zeros( 0, 4 );
stat.phases.gradnorm = zeros( 0, 4 );
if record_smoothing_trace
    stat.smoothing_trace.pre = {};
    stat.smoothing_trace.post = {};
    stat.smoothing_trace.pre_cost = {};
    stat.smoothing_trace.post_cost = {};
end
stat.timing.solver_cycle_seconds = [ ];
stat.timing.solver_cumulative_seconds = [ ];
stat.timing.console_seconds = 0;
stat.time = [ ];
t_RMAR1_total = tic;
Fh = pb_F.cost( Xh );
Gh = pb_F.rgrad( Xh );
norm_Gh = pb_F.M.norm( Xh, Gh );
stat.var_type = [ stat.var_type, 1 ];
stat.vec_cost = [ stat.vec_cost, Fh ];
stat.vec_gradnorm = [ stat.vec_gradnorm, norm_Gh ];
if record_singular_values
    % Orthonormal U and V preserve the rank-r singular values of the small core.
    singular_values = svd( Xh.S );
    outer.sigma_max = singular_values( 1 );
    outer.sigma_min = singular_values( end );
end
while norm_Gh > pars_RMAR1.tolgradnorm && iter < pars_RMAR1.maxiter

    if pars_RMAR1.verbosity >= 2
        profile_console_clock = tic;
        fprintf( '[Outer %d/%d] start: ||grad f||=%.3e, lambda=%.3e, elapsed=%.1f s.\n', ...
            iter+1, pars_RMAR1.maxiter, norm_Gh, lambda_k, toc( t_RMAR1_total ) );
        stat.timing.console_seconds = stat.timing.console_seconds+toc( profile_console_clock );
    end

    if record_smoothing_trace
        stat.smoothing_trace.pre{iter+1} = [ ];
        stat.smoothing_trace.post{iter+1} = [ ];
        stat.smoothing_trace.pre_cost{iter+1} = [ ];
        stat.smoothing_trace.post_cost{iter+1} = [ ];
    end

    stat.phases.cost( iter+1, 1 ) = Fh;
    stat.phases.gradnorm( iter+1, 1 ) = norm_Gh;
    profile_solver_clock = tic;
    profile_child_seconds = 0;
    profile_parent_attempts = 0;
    profile_parent_rejects = 0;
    stat.profile( idx_F ).calls = stat.profile( idx_F ).calls+1;

    stat.parent_diag.values( iter+1, : ) = NaN( 1, 11 );
    stat.parent_diag.values( iter+1, 1:2 ) = [ lambda_k, lambda_k ];
    lambda_used = lambda_k;   % store lambda_k used to compute the current step

    fallback_reason = 0;
    coarse_pred = NaN;

    child_attempts = 0;
    child_rejects = 0;

    if opts_rar1_presmooth.maxiter > 0

        smooth_options = rmar1SmoothingOptions( opts_rar1_presmooth, pars_RMAR1, lambda_smooth );
        smooth_options.tolgradnorm = pars_RMAR1.tolgradnorm;
        num_pre_steps = opts_rar1_presmooth.maxiter;

        max_pre_attempts = max( 20, 5*num_pre_steps );

        profile_phase_clock = tic;
        [ Xh, ~, info_pre_F ] = rmar1Smooth( ...
            pb_F, Xh, smooth_options, num_pre_steps, ...
            max_pre_attempts );
        if isfinite( info_pre_F.lambda_final )
            lambda_smooth = info_pre_F.lambda_final;
        end
        if record_smoothing_trace
            stat.smoothing_trace.pre{iter+1} = info_pre_F.accepted_gradnorm( : ).';
            stat.smoothing_trace.pre_cost{iter+1} = info_pre_F.accepted_cost( : ).';
        end
        stat.profile = rmar1PrecisionProfile( 'smooth', stat.profile, idx_F, 'pre', info_pre_F, toc( profile_phase_clock ) );

        Xh = Dirichlet_on_struct( Xh );

        Fh = pb_F.cost( Xh );

        Gh = pb_F.rgrad( Xh );

        norm_Gh = pb_F.M.norm( Xh, Gh );

    end

    stat.phases.cost( iter+1, 2 ) = Fh;
    stat.phases.gradnorm( iter+1, 2 ) = norm_Gh;

    if pars_RMAR1.verbosity >= 2 && opts_rar1_presmooth.maxiter > 0
        profile_console_clock = tic;
        fprintf( '[Outer %d/%d] presmoothing finished: ||grad f||=%.3e.\n', ...
            iter+1, pars_RMAR1.maxiter, norm_Gh );
        stat.timing.console_seconds = stat.timing.console_seconds+toc( profile_console_clock );
    end

    lambda_used = lambda_k;
    stat.parent_diag.values( iter+1, 2 ) = lambda_used;
    XH = getRestriction( R_Inj, Xh );

    coarse_core_rcond = rcond( XH.S );
    coarse_rank_valid = isfinite( coarse_core_rcond ) && ...
        coarse_core_rcond > max( size( XH.U, 1 ), size( XH.V, 1 ) )*eps( class( XH.S ) );
    if ~isfield( stat, 'coarse_rank_skips' )
        stat.coarse_rank_skips = zeros( 1, numel( hierarchy ) );
    end
    if ~coarse_rank_valid
        stat.coarse_rank_skips( idx_F ) = stat.coarse_rank_skips( idx_F )+1;
    end

    R_Gh = rmar1TransferTangent( Xh, XH, Gh, P_FW', pb_H.M );

    orthU = norm( R_Gh.Up' * XH.U, 'fro' );
    orthV = norm( R_Gh.Vp' * XH.V, 'fro' );

    if ( orthU > 1e-9 ) || ( orthV > 1e-9 )
        fprintf( '%.8e, %.8e\n', orthU, orthV );
        error( 'Restricted gradient does not satisfy the tangent space constraints!' );
    end

    norm_R_Gh = pb_H.M.norm( XH, R_Gh );

    use_taylor_fallback = false;

    if coarse_rank_valid && norm_Gh > pars_RMAR1.tolgradnorm && norm_R_Gh >= pars_RMAR1.kappa_H*norm_Gh && norm_R_Gh > pars_RMAR1.tol_coarse_gradient

        used_recursive = 1;   % Record this as a recursive step.

        XH_anchor = XH;

        stable_coarse_model = isfield( pars_RMAR1, 'coarse_stop' ) && ...
            ( strcmp( pars_RMAR1.coarse_stop.mode, 'accuracy' ) || ...
            ( isfield( pars_RMAR1.coarse_stop, 'use_stable_models' ) && ...
            pars_RMAR1.coarse_stop.use_stable_models ) ) && ...
            isfield( pb_H, 'stable_costdiff' );
        if stable_coarse_model
            [ problem_coarse_model, ~, ~, psi_decrease ] = ...
                buildCoarseModelStable( XH_anchor, R_Gh, lambda_k, pb_H );
            % A constant shift leaves the prediction unchanged and avoids
            % subtracting nearly equal absolute coarse costs.
            psi_H = @( X ) -psi_decrease( XH_anchor, X );
        else
            [ problem_coarse_model, psi_H, ~ ] = buildCoarseModel( XH_anchor, R_Gh, lambda_k, pb_H );
        end

        XH_start = XH_anchor;

        XH_star = XH_start;

        child_attempts = 0;
        child_rejects = 0;

        if idx_H == 1
            num_child_cycles = 1;
        else
            num_child_cycles = pars_RMAR1.gamma;
        end

        % Select the coarse stopping policy for this level.
        audit_coarse_stop = isfield( pars_RMAR1, 'coarse_stop' );
        use_accuracy_stop = audit_coarse_stop && ...
            strcmp( pars_RMAR1.coarse_stop.mode, 'accuracy' ) && ...
            rmar1UseAccuracyStop( pars_RMAR1.coarse_stop, idx_H );
        if audit_coarse_stop
            coarse_solver_clock = tic;
        end
        if use_accuracy_stop
            if pars_RMAR1.verbosity >= 2
                profile_console_clock = tic;
                fprintf( '[Outer %d/%d] solving coarse model L%d: theta^H=%g.\n', ...
                    iter+1, pars_RMAR1.maxiter, hierarchy( idx_H ).lev, pars_RMAR1.coarse_stop.theta_H );
                stat.timing.console_seconds = stat.timing.console_seconds+toc( profile_console_clock );
            end
            profile_child_clock = tic;
            try
                [ XH_star, ~, child_output, stat ] = rmar1SolveCoarseWithStop( ...
                    XH_anchor, problem_coarse_model, idx_H, lambda_k, ...
                    opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, ...
                    pars_RMAR1, stat, hierarchy );
            catch exception
                precision_limit = strcmp( exception.identifier, 'CoarseStop:UnmetCriterion' ) && ...
                    ( contains( exception.message, 'stopping conditions: factor_resolution.' ) || ...
                    contains( exception.message, 'stopping conditions: cost_resolution.' ) );
                if ~coarse_precision_fallback || ~precision_limit
                    rethrow( exception );
                end
                stat.coarse_precision_fallback_cycles( end+1 ) = iter+1;
                use_taylor_fallback = true;
                fallback_reason = 5;
                child_output = struct( 'local_attempts', 0, 'local_rejects', 0 );
            end
            profile_child_seconds = profile_child_seconds + toc( profile_child_clock );
            child_attempts = child_output.local_attempts;
            child_rejects = child_output.local_rejects;
            if isfield( child_output, 'local_domain_exit' ) && child_output.local_domain_exit
                % Algorithm 3.1, step 6 permits the Taylor model even when
                % the coarse gradient condition holds. A chart refusal
                % selects that model at the SAME lambda; no coarse point
                % from the incomplete solve is used or prolonged.
                use_taylor_fallback = true;
                fallback_reason = 4;
                if pars_RMAR1.verbosity >= 2
                    profile_console_clock = tic;
                    fprintf( '[Outer %d/%d] coarse chart exit: choosing fine Taylor step at unchanged lambda=%.3e.\n', ...
                        iter+1, pars_RMAR1.maxiter, lambda_k );
                    stat.timing.console_seconds = stat.timing.console_seconds+toc( profile_console_clock );
                end
            end
        else
        num_child_accepted = 0;
        fixed_cycle_solver = @RMAR1_cycle_persistentLambda;
        if stable_coarse_model
            fixed_cycle_solver = @RMAR1_cycle_stableModels;
        end
        lambda_child = pars_RMAR1.lambda_0;
        lambda_smooth_child = pars_RMAR1.lambda_0;
        for icyc = 1:num_child_cycles

            profile_child_clock = tic;
            [ XH_star, lambda_child, child_output, stat ] = fixed_cycle_solver( ...
                XH_star, problem_coarse_model, ...
                idx_H, lambda_k, ...
                opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, ...
                pars_RMAR1, stat, hierarchy, lambda_child, lambda_smooth_child );
            lambda_smooth_child = child_output.smoothing_lambda_out;
            profile_child_seconds = profile_child_seconds+toc( profile_child_clock );

            child_attempts = child_attempts + child_output.local_attempts;
            child_rejects = child_rejects  + child_output.local_rejects;

            if ~child_output.accepted
                break
            end
            num_child_accepted = num_child_accepted + 1;
        end
        if audit_coarse_stop
            stat = rmar1AuditFixedCoarseStop( stat, problem_coarse_model, ...
                XH_anchor, XH_star, idx_H, lambda_k, icyc, ...
                num_child_accepted, child_output, hierarchy, ...
                pars_RMAR1.coarse_stop, toc( coarse_solver_clock ) );
        end
        end

        if ~use_taylor_fallback
        XH_star = Dirichlet_on_struct( XH_star );

        SH_star = pb_H.M.inv_retr( XH_anchor, XH_star );

        Sh = rmar1TransferTangent( XH_anchor, Xh, SH_star, P_FW, pb_F.M );


        psi_anchor = psi_H( XH_anchor );
        psi_trial = psi_H( XH_star );
        coarse_pred = psi_anchor - psi_trial;
        pred_tol = rmar1CostResolution( psi_anchor, psi_trial );

        if stable_coarse_model
            pred_tol = 0;
        end
        pred = coarse_pred;

        if ~isfinite( pred ) || pred <= pred_tol

            use_taylor_fallback = true;
            fallback_reason = 2;

        else

            df0_coarse = pb_F.M.inner( Xh, Gh, Sh );
            norm_Sh_sq = pb_F.M.inner( Xh, Sh, Sh );
            stat.parent_diag.values( iter+1, 3:6 ) = ...
                [ sqrt( norm_Sh_sq ), -df0_coarse, lambda_k, 1 ];
        end

        end % No inverse retraction or prolongation after a chart refusal.

    else
        use_taylor_fallback = true;
        fallback_reason = 1;
    end

    if use_taylor_fallback
        used_recursive = 0;

        Sh = pb_F.M.lincomb( Xh, -1/lambda_k, Gh );

        pred = ( 1 / lambda_k ) * norm_Gh^2;
        audit_cost_tol = rmar1CostResolution( Fh, Fh );
        audit_outer_precision = ~isfinite( pred ) || pred <= 0;
    end

    if norm_Gh <= pars_RMAR1.tolgradnorm
        accept = false;
        rar_str = 'conv';
        ared = 0;
        rho = NaN;
        pred = 0;
        stepnorm = 0;
        used_recursive = 0;
        audit_outer_precision = false;
    elseif audit_outer_precision
        accept = false;
        rar_str = 'prec';
        ared = 0;
        rho = NaN;
        stepnorm = 0;
    else

        stepnorm = pb_F.M.norm( Xh, Sh );

        Xtrial = pb_F.M.retr( Xh, Sh );

        newcost = pb_F.cost( Xtrial );

        if isfield( pb_F, 'stable_costdiff' )
            [ ared, delta_norm ] = pb_F.stable_costdiff( Xh, Xtrial );
        else
            ared = Fh - newcost;
        end

        audit_cost_tol = rmar1CostResolution( Fh, newcost );
        audit_outer_precision = ~isfield( pb_F, 'stable_costdiff' ) && isfinite( ared ) && isfinite( pred ) && pred > 0 && ...
            abs( ared ) <= audit_cost_tol && pars_RMAR1.eta_1*pred <= audit_cost_tol;
        if audit_outer_precision
            accept = false;
            rar_str = 'prec';
            rho = NaN;
            stepnorm = 0;
        else
        rho = ared / pred;

        if rho >= pars_RMAR1.eta_1
            accept = true;
            rar_str = 'acc';
            Xh = Xtrial;
        else
            accept = false;
            rar_str = 'rej';
        end

        if accept
            reject_count = 0;
        else
            reject_count = reject_count + 1;
        end

        if rho >= pars_RMAR1.eta_2
            rar_str( 4 ) = '-';
            lambda_k = max( ...
                pars_RMAR1.lambda_min, ...
                pars_RMAR1.gamma_2 * lambda_k );

        elseif rho >= pars_RMAR1.eta_1

            rar_str( 4 ) = '-';
            lambda_k = max( ...
                pars_RMAR1.lambda_min, ...
                pars_RMAR1.gamma_1 * lambda_k );

        else

            rar_str( 4 ) = '+';
            lambda_k = pars_RMAR1.gamma_3 * lambda_k;

        end

    end

    end % Taylor acceptance/update skipped at cost resolution.

    stat.parent_diag.values( iter+1, 9:11 ) = ...
        [ profile_parent_attempts, profile_parent_rejects, used_recursive && accept ];
    if used_recursive && accept
        stat.parent_diag.values( iter+1, 7:8 ) = [ rho, stepnorm ];
    end
    phase_diagnostic_seconds = 0;

    if used_recursive && accept && opts_rar1_postsmooth.maxiter > 0

        smooth_options = rmar1SmoothingOptions( opts_rar1_postsmooth, pars_RMAR1, lambda_smooth );
        smooth_options.tolgradnorm = pars_RMAR1.tolgradnorm;
        num_post_steps = opts_rar1_postsmooth.maxiter;

        max_post_attempts = max( 20, 5*num_post_steps );

        profile_phase_clock = tic;
        [ Xh, ~, info_post_F ] = rmar1Smooth( ...
            pb_F, Xh, smooth_options, ...
            num_post_steps, max_post_attempts );
        if isfinite( info_post_F.lambda_final )
            lambda_smooth = info_post_F.lambda_final;
        end
        if record_smoothing_trace
            stat.smoothing_trace.post{iter+1} = info_post_F.accepted_gradnorm( : ).';
            stat.smoothing_trace.post_cost{iter+1} = info_post_F.accepted_cost( : ).';
        end
        stat.profile = rmar1PrecisionProfile( 'smooth', stat.profile, idx_F, 'post', info_post_F, toc( profile_phase_clock ) );

        Xh = Dirichlet_on_struct( Xh );

    end

    profile_solver_step_seconds = toc( profile_solver_clock )-phase_diagnostic_seconds;
    stat.time( iter+1 ) = toc( t_RMAR1_total );

    profile_gradient_clock = tic;
    Fh = pb_F.cost( Xh );
    Gh = pb_F.rgrad( Xh );
    norm_Gh = pb_F.M.norm( Xh, Gh );
    profile_solver_seconds = profile_solver_step_seconds+toc( profile_gradient_clock );
    stat.phases.cost( iter+1, 4 ) = Fh;
    stat.phases.gradnorm( iter+1, 4 ) = norm_Gh;
    stat.timing.solver_cycle_seconds( iter+1 ) = profile_solver_seconds;
    stat.timing.solver_cumulative_seconds( iter+1 ) = sum( stat.timing.solver_cycle_seconds );
    stat.profile( idx_F ).inclusive_seconds = stat.profile( idx_F ).inclusive_seconds+profile_solver_seconds;
    stat.profile( idx_F ).self_seconds = stat.profile( idx_F ).self_seconds+profile_solver_seconds-profile_child_seconds;
    stat.profile( idx_F ).attempts = stat.profile( idx_F ).attempts+1;
    stat.profile( idx_F ).rejected = stat.profile( idx_F ).rejected+( ~accept && ~audit_outer_precision );
    stat.profile( idx_F ).recursive_accepted = stat.profile( idx_F ).recursive_accepted+( accept && used_recursive );
    stat.profile( idx_F ).taylor_accepted = stat.profile( idx_F ).taylor_accepted+( accept && ~used_recursive );
    stat.profile( idx_F ).failed_calls = stat.profile( idx_F ).failed_calls+( ~accept && ~audit_outer_precision );
    stat.profile( idx_F ).precision_stops = stat.profile( idx_F ).precision_stops+audit_outer_precision;
    stat.profile( idx_F ).parent_ar_attempts = stat.profile( idx_F ).parent_ar_attempts+profile_parent_attempts;
    stat.profile( idx_F ).parent_ar_rejected = stat.profile( idx_F ).parent_ar_rejected+profile_parent_rejects;

    stat.vec_cost = [ stat.vec_cost, Fh ];
    stat.vec_gradnorm = [ stat.vec_gradnorm, norm_Gh ];
    if record_singular_values
        singular_values = svd( Xh.S );
        outer.sigma_max( end+1 ) = singular_values( 1 );
        outer.sigma_min( end+1 ) = singular_values( end );
    end

    stat.rho( end+1 ) = rho;
    stat.lambda( end+1 ) = lambda_used;
    stat.accepted( end+1 ) = accept;
    stat.step_type( end+1 ) = used_recursive;
    stat.pred( end+1 ) = pred;
    stat.ared( end+1 ) = ared;
    stat.stepnorm( end+1 ) = stepnorm;
    stat.fallback_reason( end+1 ) = fallback_reason;
    stat.coarse_pred( end+1 ) = coarse_pred;
    stat.child_attempts( end+1 ) = child_attempts;
    stat.child_rejects( end+1 ) = child_rejects;

    if pars_RMAR1.verbosity >= 2
        profile_console_clock = tic;
        fprintf( '[Outer %d/%d] end: ||grad f||=%.3e, status=%s, cycle=%.2f s, elapsed=%.1f s.\n', ...
            iter+1, pars_RMAR1.maxiter, norm_Gh, strtrim( rar_str ), ...
            toc( profile_solver_clock ), toc( t_RMAR1_total ) );
        stat.timing.console_seconds = stat.timing.console_seconds+toc( profile_console_clock );
    end

    if reject_count >= pars_RMAR1.reject_max
        warning( 'Too many consecutive rejected steps. Stopping iteration.' );
        break;
    end

    iter = iter + 1;

    if audit_outer_precision
        break
    end
end   % end main loop
output.model_construction = 'physical_coarse_base';
output.time = toc( t_RMAR1_total );
output.iter = numel( stat.vec_cost )-1;
output.cost = Fh;
output.gradnorm = norm_Gh;
output.converged = norm_Gh <= pars_RMAR1.tolgradnorm;
output.precision_limited = audit_outer_precision;
output.lambda_final = lambda_k;
output.algorithm = 'riemannian_mar1_revised';
output.smoothing_regularization = 'separate_state';
output.smoothing_lambda_final = lambda_smooth;
output.tangent_transfer = 'ambient_projected_adjoint';
output.stop_reason = 'iteration budget';
if output.converged
    output.stop_reason = 'gradient tolerance';
elseif audit_outer_precision
    output.stop_reason = 'cost resolution';
elseif reject_count >= pars_RMAR1.reject_max
    output.stop_reason = 'rejection budget';
end
outer.cost = stat.vec_cost;
outer.gradnorm = stat.vec_gradnorm;
outer.iteration = 0:output.iter;
outer.time = [ 0, stat.time ];
diagnostics = stat.profile;
% The third phase is deliberately not evaluated in a timed benchmark.
stat.phases.cost( :, 3 ) = NaN;
stat.phases.gradnorm( :, 3 ) = NaN;
end
