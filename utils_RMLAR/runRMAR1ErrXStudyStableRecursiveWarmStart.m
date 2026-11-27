function [ Xh, stat, outer, diagnostics, output ] = runRMAR1ErrXStudyStableRecursiveWarmStart( ...
    X0, hierarchy, opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, pars_RMAR1, run_options )

% function [ Xh, stat, outer, diagnostics, output ] = runRMAR1ErrXStudyStableRecursiveWarmStart( ...
%     X0, hierarchy, opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, pars_RMAR1, run_options )
% Purpose: Runs the reference-error study using stable physical and coherent
%          cost differences at every level of the RMAR1 hierarchy.
% Created:     Not recorded
% Last change: 2026.11.17

%   Nov 17, 2026:
%       Isolated per-level warm starts for new recursive MAR1 solves.
%       Preserve same-model continuation, smoothing, geometry and stopping.

%   Oct 27, 2026:
%       Use fixed coarse budgets by default; retain explicit accuracy solves.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

pars_RMAR1 = rmar1CoarseStopDefaults( pars_RMAR1 );

if ~isfield( run_options, 'stable_problem_type' )
    run_options.stable_problem_type = 'LYAP';
end
run_options.stable_problem_type = normalizeProblemType( run_options.stable_problem_type );
assert( ismember( run_options.stable_problem_type, {'LYAP', 'NPDE'} ), ...
    'StableRecursive:Problem', 'Choose LYAP or NPDE for the rank-adaptivity study.' );
assert( isfield( run_options, 'stable_Ah_all' ) && ...
    numel( run_options.stable_Ah_all )==numel( hierarchy ), ...
    'StableRecursive:Operators', 'Supply one operator per hierarchy level.' );
assert( isfield( run_options, 'stable_Ah' ) && ...
    isequal( size( run_options.stable_Ah ), [ size( X0.U, 1 ), size( X0.U, 1 ) ] ), ...
    'StableStudy:Operator', 'Supply the physical operator Ah.' );
% The loop is based on the 2026.09.18 coarse-start implementation.
% Record err-X relative to the full-space reference at each outer iterate.
% The solver timer includes the initial stopping test and outer iterations.
assert( nargin==7 && isstruct( run_options ) && ...
    isfield( run_options, 'reference_full' ), ...
    'ErrXStudy:Reference', 'Supply the validated full-rank reference.' );
X_ref_full = run_options.reference_full;
assert( isnumeric( X_ref_full ) && isreal( X_ref_full ) && ...
    isequal( size( X_ref_full ), [ size( X0.U, 1 ), size( X0.V, 1 ) ] ) && ...
    all( isfinite( X_ref_full( : ) ) ), ...
    'ErrXStudy:Reference', 'Reference dimensions or entries are invalid.' );
norm_ref_full = norm( X_ref_full, 'fro' );
assert( isfinite( norm_ref_full ) && norm_ref_full>0, ...
    'ErrXStudy:Reference', 'Reference norm must be positive.' );
num_levels = numel( hierarchy );
for stable_j = 1:num_levels
    physical_j = hierarchy( stable_j ).problem;
    Ah_j = run_options.stable_Ah_all{stable_j};
    assert( isequal( size( Ah_j ), [ hierarchy( stable_j ).n, hierarchy( stable_j ).n ] ), ...
        'StableRecursive:Operator', 'Wrong level operator.' );
    if strcmp( run_options.stable_problem_type, 'NPDE' )
        lambda_j = hierarchy( stable_j ).pars.lambda;
        hierarchy( stable_j ).problem.stable_costdiff = ...
            @( x, y ) rmar1NPDEStableDecrease( physical_j, Ah_j, lambda_j, x, y );
    else
        hierarchy( stable_j ).problem.stable_costdiff = ...
            @( x, y ) rmar1LYAPStableDecrease( physical_j, Ah_j, x, y );
    end
end
idx_F = num_levels;
idx_H = idx_F-1;
assert( idx_H>=1, 'At least two levels are required.' );
pb_F = hierarchy( idx_F ).problem;
pb_H = hierarchy( idx_H ).problem;
stat = initializeRMAR1Stats( hierarchy( idx_F ).lev );
stat.coarse_step_norm = [ ];
stat.coarse_cost_anchor = [ ];
stat.coarse_cost_trial = [ ];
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
stat.timing.solver_cycle_seconds = [ ];
stat.timing.solver_cumulative_seconds = [ ];
stat.timing.console_seconds = 0;
stat.time = [ ];
collect_progress = isfield( run_options, 'collect_progress' ) && ...
    run_options.collect_progress;
rank_control_enabled = isfield( run_options, 'rank_control' ) && ...
    run_options.rank_control.enabled;
if rank_control_enabled
    rank_control = run_options.rank_control;
    if ~isfield( rank_control, 'max_tangent_to_ambient_ratio' )
        rank_control.max_tangent_to_ambient_ratio = Inf;
    end
    assert( isfield( rank_control, 'min_cycles' ) && ...
        isfield( rank_control, 'gradient_tolerance' ) && ...
        isfield( rank_control, 'step_fraction' ) && ...
        isfield( rank_control, 'patience' ) && ...
        isfield( rank_control, 'ambient_gradient_tolerance' ) && ...
        isfield( rank_control, 'final_step_fraction' ) && ...
        isfield( rank_control, 'final_patience' ) && ...
        rank_control.min_cycles>=1 && rank_control.patience>=1 && ...
        rank_control.gradient_tolerance>0 && ...
        rank_control.step_fraction>0 && rank_control.step_fraction<1 && ...
        rank_control.ambient_gradient_tolerance>0 && ...
        rank_control.final_step_fraction>0 && ...
        rank_control.final_step_fraction<rank_control.step_fraction && ...
        rank_control.final_patience>=1 && ...
        rank_control.max_tangent_to_ambient_ratio>0, ...
        'StableRecursive:RankControl', 'Invalid rank-control settings.' );
    collect_progress = true;
end
rank_plateau = false;
rank_streak = 0;
final_streak = 0;
if collect_progress
    stat.progress.net_stepnorm = [ ];
    stat.progress.net_decrease = [ ];
    stat.progress.relative_stepnorm = [ ];
    stat.progress.rank_streak = [ ];
    stat.progress.final_streak = [ ];
    stat.progress.tangent_to_ambient_ratio = [ ];
end
t_RMAR1_total = tic;
Fh = pb_F.cost( Xh );
Gh = pb_F.rgrad( Xh );
norm_Gh = pb_F.M.norm( Xh, Gh );
stat.var_type = [ stat.var_type, 1 ];
stat.vec_cost = [ stat.vec_cost, Fh ];
stat.vec_gradnorm = [ stat.vec_gradnorm, norm_Gh ];
stat.rel_err_full = norm( X_ref_full-Xh.U*Xh.S*Xh.V', 'fro' )/norm_ref_full;
while norm_Gh > pars_RMAR1.tolgradnorm && iter < pars_RMAR1.maxiter
    if collect_progress
        X_cycle_start = Xh;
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
    coarse_step_norm = NaN;
    coarse_cost_anchor = NaN;
    coarse_cost_trial = NaN;

    child_attempts = 0;
    child_rejects = 0;

    if opts_rar1_presmooth.maxiter > 0

        smooth_options = rmar1SmoothingOptions( opts_rar1_presmooth, pars_RMAR1, lambda_smooth );
        smooth_options.tolgradnorm = pars_RMAR1.tolgradnorm;
        num_pre_steps = opts_rar1_presmooth.maxiter;

        max_pre_attempts = max( 20, 5*num_pre_steps );

        profile_phase_clock = tic;
        [ Xh, ~, info_pre_F ] = rmar1SmoothLYAPStable( ...
            pb_F, Xh, smooth_options, num_pre_steps, ...
            max_pre_attempts );
        if isfinite( info_pre_F.lambda_final )
            lambda_smooth = info_pre_F.lambda_final;
        end
        stat.profile = rmar1PrecisionProfile( 'smooth', stat.profile, idx_F, 'pre', info_pre_F, toc( profile_phase_clock ) );

        Xh = Dirichlet_on_struct( Xh );

        Fh = pb_F.cost( Xh );

        Gh = pb_F.rgrad( Xh );

        norm_Gh = pb_F.M.norm( Xh, Gh );

    end

    stat.phases.cost( iter+1, 2 ) = Fh;
    stat.phases.gradnorm( iter+1, 2 ) = norm_Gh;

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

        [ problem_coarse_model, psi_H, ~, psi_H_decrease ] = ...
            buildCoarseModelStable( XH_anchor, R_Gh, lambda_k, pb_H );

        XH_start = XH_anchor;

        XH_star = XH_start;

        child_attempts = 0;
        child_rejects = 0;

        if idx_H == 1
            num_child_cycles = 1;
        else
            num_child_cycles = pars_RMAR1.gamma;
        end

        if strcmp( pars_RMAR1.coarse_stop.mode, 'accuracy' )
            profile_child_clock = tic;
            [ XH_star, ~, child_output, stat ] = rmar1SolveCoarseWithStopWarmStart( ...
                XH_anchor, problem_coarse_model, idx_H, lambda_k, ...
                opts_rar1_presmooth, opts_rar1_postsmooth, options_rar2, ...
                pars_RMAR1, stat, hierarchy );
            profile_child_seconds = profile_child_seconds+toc( profile_child_clock );
            child_attempts = child_output.local_attempts;
            child_rejects = child_output.local_rejects;
        else
            lambda_child = pars_RMAR1.lambda_0;
            if idx_H > 1
                [ lambda_child, stat ] = rmar1SeedRecursiveSolve( pars_RMAR1, stat, idx_H, lambda_k );
            end
            lambda_smooth_child = pars_RMAR1.lambda_0;
            for icyc = 1:num_child_cycles

                profile_child_clock = tic;
                [ XH_star, lambda_child, child_output, stat ] = RMAR1_cycle_stableModelsWarmStart( ...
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

            end
        end

        XH_star = Dirichlet_on_struct( XH_star );

        SH_star = pb_H.M.inv_retr( XH_anchor, XH_star );
        coarse_step_norm = pb_H.M.norm( XH_anchor, SH_star );

        Sh = rmar1TransferTangent( XH_anchor, Xh, SH_star, P_FW, pb_F.M );


        psi_anchor = psi_H( XH_anchor );
        psi_trial = psi_H( XH_star );
        coarse_cost_anchor = psi_anchor;
        coarse_cost_trial = psi_trial;
        [ coarse_pred, coarse_delta_norm ] = psi_H_decrease( XH_anchor, XH_star );

        pred = coarse_pred;

        if ~isfinite( pred ) || pred <= 0 || ...
                coarse_delta_norm <= 8*eps*norm( XH_anchor.S, 'fro' )

            use_taylor_fallback = true;
            fallback_reason = 2;

        else

            df0_coarse = pb_F.M.inner( Xh, Gh, Sh );
            norm_Sh_sq = pb_F.M.inner( Xh, Sh, Sh );
            stat.parent_diag.values( iter+1, 3:6 ) = ...
                [ sqrt( norm_Sh_sq ), -df0_coarse, lambda_k, 1 ];
        end


    else
        use_taylor_fallback = true;
        fallback_reason = 1;
    end

    if use_taylor_fallback
        used_recursive = 0;

        Sh = pb_F.M.lincomb( Xh, -1/lambda_k, Gh );

        pred = ( 1 / lambda_k ) * norm_Gh^2;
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

        [ ared, delta_norm ] = pb_F.stable_costdiff( Xh, Xtrial );
        audit_outer_precision = delta_norm <= 8*eps*norm( Xh.S, 'fro' );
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

    if isfield( run_options, 'record_after_corr' ) && run_options.record_after_corr
        phase_clock = tic;
        stat.phases.cost( iter+1, 3 ) = pb_F.cost( Xh );
        grad_after_corr = pb_F.rgrad( Xh );
        stat.phases.gradnorm( iter+1, 3 ) = pb_F.M.norm( Xh, grad_after_corr );
        phase_diagnostic_seconds = toc( phase_clock );
    end

    if used_recursive && accept

        smooth_options = rmar1SmoothingOptions( opts_rar1_postsmooth, pars_RMAR1, lambda_smooth );
        smooth_options.tolgradnorm = pars_RMAR1.tolgradnorm;
        num_post_steps = opts_rar1_postsmooth.maxiter;

        max_post_attempts = max( 20, 5*num_post_steps );

        profile_phase_clock = tic;
        [ Xh, ~, info_post_F ] = rmar1SmoothLYAPStable( ...
            pb_F, Xh, smooth_options, ...
            num_post_steps, max_post_attempts );
        if isfinite( info_post_F.lambda_final )
            lambda_smooth = info_post_F.lambda_final;
        end
        stat.profile = rmar1PrecisionProfile( 'smooth', stat.profile, idx_F, 'post', info_post_F, toc( profile_phase_clock ) );

        Xh = Dirichlet_on_struct( Xh );

    end

    if collect_progress
        [ net_decrease, net_stepnorm ] = pb_F.stable_costdiff( X_cycle_start, Xh );
        stat.progress.net_stepnorm( iter+1 ) = net_stepnorm;
        stat.progress.net_decrease( iter+1 ) = net_decrease;
        stat.progress.relative_stepnorm( iter+1 ) = ...
            net_stepnorm/max( norm( X_cycle_start.S, 'fro' ), realmin );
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
    stat.rel_err_full( end+1 ) = ...
        norm( X_ref_full-Xh.U*Xh.S*Xh.V', 'fro' )/norm_ref_full;

    stat.rho( end+1 ) = rho;
    stat.lambda( end+1 ) = lambda_used;
    stat.accepted( end+1 ) = accept;
    stat.step_type( end+1 ) = used_recursive;
    stat.pred( end+1 ) = pred;
    stat.ared( end+1 ) = ared;
    stat.stepnorm( end+1 ) = stepnorm;
    stat.fallback_reason( end+1 ) = fallback_reason;
    stat.coarse_pred( end+1 ) = coarse_pred;
    stat.coarse_step_norm( end+1 ) = coarse_step_norm;
    stat.coarse_cost_anchor( end+1 ) = coarse_cost_anchor;
    stat.coarse_cost_trial( end+1 ) = coarse_cost_trial;
    stat.child_attempts( end+1 ) = child_attempts;
    stat.child_rejects( end+1 ) = child_rejects;

    if rank_control_enabled
        step_peak = max( stat.progress.relative_stepnorm );
        is_small_step = step_peak>0 && ...
            stat.progress.relative_stepnorm( end ) <= ...
                rank_control.step_fraction*step_peak;
        if iter+1>=rank_control.min_cycles && ...
                norm_Gh<=rank_control.gradient_tolerance && is_small_step
            rank_streak = rank_streak+1;
        else
            rank_streak = 0;
        end
        is_final_small_step = step_peak>0 && ...
            stat.progress.relative_stepnorm( end ) <= ...
                rank_control.final_step_fraction*step_peak;
        if iter+1>=rank_control.min_cycles && ...
                norm_Gh<=rank_control.gradient_tolerance && is_final_small_step
            final_streak = final_streak+1;
        else
            final_streak = 0;
        end
        rank_plateau = false;
        tangent_to_ambient_ratio = NaN;
        if rank_streak>=rank_control.patience || ...
                final_streak>=rank_control.final_patience
            ambient_gradient = pb_F.egrad( Xh );
            ambient_gradnorm = sqrt( max( 0, real( trace( ...
                ( ambient_gradient.U'*ambient_gradient.U )* ...
                ambient_gradient.S* ...
                ( ambient_gradient.V'*ambient_gradient.V )* ...
                ambient_gradient.S' ) ) ) );
            tangent_to_ambient_ratio = norm_Gh/max( ambient_gradnorm, realmin );
            rank_plateau = ( ambient_gradnorm> ...
                rank_control.ambient_gradient_tolerance && ...
                rank_streak>=rank_control.patience && ...
                tangent_to_ambient_ratio<= ...
                rank_control.max_tangent_to_ambient_ratio ) || ...
                ( ambient_gradnorm<= ...
                rank_control.ambient_gradient_tolerance && ...
                final_streak>=rank_control.final_patience );
        end
    end
    if collect_progress
        stat.progress.rank_streak( iter+1 ) = rank_streak;
        stat.progress.final_streak( iter+1 ) = final_streak;
        if rank_control_enabled
            stat.progress.tangent_to_ambient_ratio( iter+1 ) = ...
                tangent_to_ambient_ratio;
        end
    end

    if reject_count >= pars_RMAR1.reject_max
        warning( 'Too many consecutive rejected steps. Stopping iteration.' );
        break;
    end

    iter = iter + 1;

    if pars_RMAR1.verbosity >= 2
        profile_console_clock = tic;
        fprintf( '   %s\n ', rar_str );
        stat.timing.console_seconds = stat.timing.console_seconds+toc( profile_console_clock );
    end

    if audit_outer_precision || rank_plateau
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
output.rank_plateau = rank_plateau;
output.rank_streak = rank_streak;
output.lambda_final = lambda_k;
output.algorithm = 'riemannian_mar1_revised_recursive_warm_start';
output.recursive_regularization = 'per_level_warm_start';
if isfield( stat, 'recursive_warm_start' )
    output.recursive_warm_start = stat.recursive_warm_start;
end
output.smoothing_regularization = 'separate_state';
output.smoothing_lambda_final = lambda_smooth;
output.tangent_transfer = 'ambient_projected_adjoint';
output.stop_reason = 'iteration budget';
output.stable_cost_difference = true;
if output.converged
    output.stop_reason = 'gradient tolerance';
elseif audit_outer_precision
    output.stop_reason = 'cost resolution';
elseif reject_count >= pars_RMAR1.reject_max
    output.stop_reason = 'rejection budget';
elseif rank_plateau
    output.stop_reason = 'rank plateau';
end
outer.cost = stat.vec_cost;
outer.gradnorm = stat.vec_gradnorm;
outer.rel_err_full = stat.rel_err_full;
outer.iteration = 0:output.iter;
outer.time = [ 0, stat.time ];
if collect_progress
    outer.progress = stat.progress;
end
diagnostics = stat.profile;
% The third phase is evaluated only by the explicit diagnostic probe.
if ~isfield( run_options, 'record_after_corr' ) || ~run_options.record_after_corr
    stat.phases.cost( :, 3 ) = NaN;
    stat.phases.gradnorm( :, 3 ) = NaN;
end
end
