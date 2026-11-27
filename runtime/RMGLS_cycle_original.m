function [ Wh, Dh, output, stat ] = RMGLS_cycle_original( ...
    Wh, R_Gh, options_sd_pre, options_sd_post, ...
    options_tr, options_ls, pars, stat, Gamma_h, Precomputed )

% function [ Wh, Dh, output, stat ] = RMGLS_cycle_original( ...
%     Wh, R_Gh, options_sd_pre, options_sd_post, ...
%     options_tr, options_ls, pars, stat, Gamma_h, Precomputed )
% Purpose: Performs the original recursive RMGLS cycle used in the RMGLS and
%          RMAR1 comparison experiments.
% Created:     2026.09.11
% Last change: 2026.11.27

%   Nov 27, 2026:
%       This release keeps the steepest descent and modified Goldstein
%       configuration used for the manuscript timing comparison.
%
%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble in the RMLAR documentation style.
%       Previous last-change date recorded in this file: 2026.09.11.

% Original RMGLS recursive cycle from the paper implementation, isolated
% under a dedicated function name for RMGLS/RMAR1 comparison experiments.
%
% Input:
%   Wh          : current fixed-rank iterate
%   R_Gh        : restricted gradient from the parent level
%   options_sd_pre  : presmoothing options
%   options_sd_post : postsmoothing options
%   options_tr  : coarsest-level trust-region options
%   options_ls  : line-search options
%   pars        : RMGLS parameters and current-level metadata
%   stat        : RMGLS statistics structure
%   Gamma_h     : level-dependent right-hand sides
%   Precomputed : level-dependent discretization data
%
% Output:
%   Wh     : updated current-level iterate
%   Dh     : correction direction returned to the parent level
%   output : cycle information
%   stat   : updated statistics structure
%
% Pre- and postsmoothing use separate steepest-descent budgets to match
% the RMAR1 benchmark. Coarse-grid corrections use the modified Goldstein
% line search.
%
%==========================================================================

%   Dec 9, 2025:
%       Removed global variables. Added Gamma_h and Precomputed to the 
%       input variables.
%   May 27, 2020:
%       Added 'problem.eval_phi' and 'problem.eval_phidphi'.
%   May 23, 2020:
%       Code cleanup.


% Record a change of level when entering the cycle.

if pars.lev~= stat.iter_hist( end )
     stat.iter_count = stat.iter_count + 1;
     stat.iter_hist = [ stat.iter_hist, pars.lev ];
end

output.msg = 'entered';

% Define problem structure for the current level.
n_h = 2^pars.lev + 1;
model = getProblemModel( pars.problem_type );

% Pick the manifold of matrices of size n_h x n_h of fixed rank k.
problem_Riemannian.M = fixedrankembeddedfactory_modified( n_h, n_h, pars.K, pars.retr_type );

% Compute function and Riemannian gradient using the selected model.
Fh = model.cost_from_struct( Wh, pars, Gamma_h, Precomputed );
Gh = problem_Riemannian.M.egrad2rgrad( Wh, ...
    model.egrad_from_struct( Wh, pars, Gamma_h, Precomputed ) );

if pars.lev == pars.lev_finest    % On the finest level, there is no term v_h.
    problem_Riemannian.cost = @( X ) model.cost_from_struct( X, pars, Gamma_h, Precomputed );
    problem_Riemannian.egrad = @( X ) model.egrad_from_struct( X, pars, Gamma_h, Precomputed );
    problem_Riemannian.rgrad = @( X ) problem_Riemannian.M.egrad2rgrad( X, problem_Riemannian.egrad( X ) );
elseif pars.lev == pars.lev_coarsest
    % Solve the coarsest model in Euclidean space.
    problem_Euclidean.M = euclideanfactory( n_h, n_h );
    % Convert the coarse starting point to a full matrix for trust regions.
    WH_mat = Wh.U * Wh.S * Wh.V';
    % Convert R_Gh to matrix form
    R_Gh_mat = problem_Riemannian.M.tangent2matrix( Wh, R_Gh );
    egrad_H = model.egrad( WH_mat, pars, Gamma_h, Precomputed );
    % MS, 26.04.2019: Perform the subtraction vH_mat = egrad_H - R_Gh_mat;
    % The function X_plus_Y preserves the boundary conditions.
    vH_mat = X_plus_Y( egrad_H, R_Gh_mat, -1 );           
    problem_Euclidean.cost = @( X ) model.cost_psi( X, vH_mat, pars, Gamma_h, Precomputed );
    problem_Euclidean.egrad = @( X ) model.egrad_psi( X, vH_mat, pars, Gamma_h, Precomputed );
    problem_Euclidean.ehess = @( X, H ) model.ehess( X, H, pars, Precomputed );
else
    Kh = SubtractTangentVectors( Gh, R_Gh );
    Gh = R_Gh;
    % Subtract the inverse-retraction correction from the intermediate-level cost.
    problem_Riemannian.cost = @( X ) model.cost_from_struct( X, pars, Gamma_h, Precomputed ) ...
        - problem_Riemannian.M.inner( Wh, Kh, problem_Riemannian.M.inv_retr( Wh, X ) );
    
    % Embed Kh in the ambient space for the Euclidean gradient correction.
    Kh_amb = problem_Riemannian.M.tangent2ambient( Wh, Kh );
    problem_Riemannian.egrad = @( X ) Subtract_Ambient( ...
        model.egrad_from_struct( X, pars, Gamma_h, Precomputed ), Kh_amb );
    problem_Riemannian.rgrad = @( X ) problem_Riemannian.M.egrad2rgrad( X, problem_Riemannian.egrad( X ) );
end

% Store presmoothing values for the modified Goldstein condition.
Wh_0 = Wh;
Fh_0 = Fh;
Gh_0 = Gh;

% Pre-smoothing
if pars.lev > pars.lev_coarsest
    % Apply steepest descent on the fixed-rank manifold.
    [ Wh, Fh, info_sd, ~ ] = steepestdescent( problem_Riemannian, Wh, options_sd_pre );
    
    % Apply boundary conditions on the factorized form:
    [ Wh ] = Dirichlet_on_struct( Wh );
    
    % Evaluate the Riemannian gradient after presmoothing.
    Gh = problem_Riemannian.rgrad( Wh );
    
    if pars.lev == pars.lev_finest
        % store information for final statistics
        stat.var_type = [ stat.var_type, zeros( 1, length( [ info_sd.cost ] ) ) ];
        stat.vec_cost = [ stat.vec_cost, [ info_sd.cost ] ];
        stat.vec_gradnorm = [ stat.vec_gradnorm, [ info_sd.gradnorm ] ];
    end
end

if  pars.lev == pars.lev_coarsest

    stat.iter_count_coarsest_lev = stat.iter_count_coarsest_lev + 1;
    
    [ WH_star_Euclidean, ~, info_tr, ~ ] = trustregions( problem_Euclidean, WH_mat, options_tr );
    
    % Check that trustregions solved the problem accurately
    tr_gradnorm = [ info_tr.gradnorm ];
    if tr_gradnorm( end ) > options_tr.tolgradnorm
        warning( 'trustregions did not reached desired convergence of %.d. Last gradnorm = %.8e.', options_tr.tolgradnorm, tr_gradnorm( end ) );
    end
    
    % Form the Euclidean displacement from WH_mat to the coarse solution.
    Dh_mat = X_plus_Y( WH_star_Euclidean, WH_mat, -1 );    
    
    % Convert it to a USV' format and truncate the rank
    [ U, S, V ] = svd( Dh_mat );
    Dh.U = U( :, 1:pars.K );
    Dh.S = S( 1:pars.K, 1:pars.K );
    Dh.V = V( :, 1:pars.K );
    
    % Project the correction onto the tangent space at Wh.
    Dh = problem_Riemannian.M.proj( Wh, Dh );
    
    %----------------------------------------------------------------------
    % Check the tangent-space constraints on Dh.
    if ( norm( Dh.Up' * Wh.U, 'fro' ) > 1e-13 ) || ( norm( Dh.Vp' * Wh.V, 'fro' ) > 1e-13 )
        fprintf( '%.8e, %.8e', norm( Dh.Up' * Wh.U, 'fro' ), norm( Dh.Vp' * Wh.V, 'fro' ) );
        error( 'Dh does not satisfy the tangent space constraints!' );
    end
    %----------------------------------------------------------------------
else
    pars_low = pars;                % Inherit the current parameters for the coarse level.
    pars_low.lev = pars.lev - 1;    % Select the next coarser level.
    
    % Compute injection and full-weighting restriction operators
    % Injection is used for Wh, while full-weighting (FW) is used for
    % gradients Gh and directions Dh
    R_Inj = getInjectionMatrix( n_h );
    R_FW = get_FW_restriction( n_h );
    P_FW = ( 1/pars.sigma ) * R_FW';
    
    % Get WH
    WH = getRestriction( R_Inj, Wh );
    
    % Get restricted gradient:
    R_Gh.Up = R_FW * Gh.Up;
    R_Gh.M = Gh.M;
    R_Gh.Vp = R_FW * Gh.Vp;
    
    %----------------------------------------------------------------------
    % Project the restricted gradient onto the coarse tangent space.
    R_Gh = problem_Riemannian.M.tangent( WH, R_Gh );     % 03.05.2019
    if ( norm( R_Gh.Up' * WH.U, 'fro' ) > 1e-13 ) || ( norm( R_Gh.Vp' * WH.V, 'fro' ) > 1e-13 )
        fprintf( '%.8e, %.8e', norm( R_Gh.Up' * WH.U, 'fro' ), norm( R_Gh.Vp' * WH.V, 'fro' ) );
        error( 'Restricted gradient does not satisfy the tangent space constraints!' );
    end
    %----------------------------------------------------------------------
    
    % Visit the next coarser level pars.gamma times.
    for i = 1:pars.gamma
        [ WH, DH, output, stat ] = RMGLS_cycle_original( ...
            WH, R_Gh, options_sd_pre, options_sd_post, ...
            options_tr, options_ls, pars_low, stat, Gamma_h, Precomputed );
    end
    
    % For the stats: will save the number of iterations together with the
    % level on which they are performed.
    stat.iter_count = stat.iter_count + 1;
    % Record the return to the current level.
    stat.iter_hist = [ stat.iter_hist, pars.lev ];
   
    % Prolongation of the search direction:
    Dh.Up = P_FW * DH.Up;
    Dh.M = DH.M;
    Dh.Vp = P_FW * DH.Vp;
    
    %----------------------------------------------------------------------
    % Project the prolonged direction onto the tangent space at Wh.
    Dh = problem_Riemannian.M.tangent( Wh, Dh );
    %----------------------------------------------------------------------
    % Apply the modified Goldstein line search to the coarse-grid correction.
    df0 = problem_Riemannian.M.inner( Wh, Gh, Dh );
    [ ~, Wh, ~, ~ ] = linesearch_modified_goldstein( problem_Riemannian, Wh, Wh_0, Dh, Fh, Fh_0, Gh_0, df0, options_ls );
    
    % Record the cost and gradient norm after the finest-level correction.
    if pars.lev == pars.lev_finest
        Fh = problem_Riemannian.cost( Wh );
        Gh = problem_Riemannian.rgrad( Wh );
        norm_Gh = problem_Riemannian.M.norm( Wh, Gh );
        % Mark this point as a recursive point
        stat.var_type = [ stat.var_type, 1 ];
        stat.vec_cost = [ stat.vec_cost, Fh ];
        stat.vec_gradnorm = [ stat.vec_gradnorm, norm_Gh ];
    end
    
    %----------------------------------------------------------------------
    % Post-smoothing
    [ Wh, ~, info_sd, ~ ] = steepestdescent( problem_Riemannian, Wh, options_sd_post );

    % Apply boundary conditions on the factorized form:
    [ Wh ] = Dirichlet_on_struct( Wh );

    if pars.lev == pars.lev_finest
        % store information for final statistics
        stat.var_type = [ stat.var_type, 2*ones( 1, length( [ info_sd.cost ] ) ) ];
        stat.vec_cost = [ stat.vec_cost, [ info_sd.cost ] ];
        stat.vec_gradnorm = [ stat.vec_gradnorm, [ info_sd.gradnorm ] ];
    end
    %----------------------------------------------------------------------
    
    % Inverse retraction to get the direction
    Dh = problem_Riemannian.M.inv_retr( Wh_0, Wh );
    
end
% End of main if statement
%--------------------------------------------------------------------------

end
