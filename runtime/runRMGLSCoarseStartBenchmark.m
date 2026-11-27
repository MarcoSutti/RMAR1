function [ Wh, stat, outer, output ] = runRMGLSCoarseStartBenchmark( ...
    X0, problem_finest, pars_RMGLS, options_sd_pre, options_sd_post, ...
    options_tr, options_ls, Gamma_h, Precomputed )

% function [ Wh, stat, outer, output ] = runRMGLSCoarseStartBenchmark( ...
%     X0, problem_finest, pars_RMGLS, options_sd_pre, options_sd_post, ...
%     options_tr, options_ls, Gamma_h, Precomputed )
% Purpose: Runs the original RMGLS algorithm from the prescribed coarse-start
%          initial point and records its outer histories and statistics.
% Created:     2026.09.11
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble in the RMLAR documentation style.
%       Previous last-change date recorded in this file: 2026.09.11.

% Run the original RMGLS algorithm from a prescribed initial point.
%
% Input:
%   X0              : common initial point
%   problem_finest  : finest-level physical optimization problem
%   pars_RMGLS      : RMGLS parameters
%   options_sd_pre  : steepest-descent presmoothing options
%   options_sd_post : steepest-descent postsmoothing options
%   options_tr      : coarsest-level trust-region options
%   options_ls      : RMGLS line-search options
%   Gamma_h         : level-dependent right-hand sides
%   Precomputed     : level-dependent discretization data
%
% Output:
%   Wh      : final RMGLS iterate
%   stat    : original RMGLS internal statistics
%   outer   : histories sampled once per RMGLS outer cycle
%   output  : termination information
%
% The outer histories support comparison with RMAR1 at cycle endpoints.
% The statistics fields vec_cost and vec_gradnorm also include smoothing
% substeps on the finest level.

pars_RMGLS.lev = pars_RMGLS.lev_finest;

stat.var_type = [ ];
stat.vec_cost = [ ];
stat.vec_gradnorm = [ ];
stat.rel_err = [ ];
stat.norm_res = [ ];
stat.res_BW = [ ];
stat.iter_count = 1;
stat.iter_count_coarsest_lev = 0;
stat.iter_hist = pars_RMGLS.lev_finest;
stat.cycle_history = pars_RMGLS.lev_finest;

% Evaluate the gradient at the shared starting point.
t_start = tic;
Wh = X0;
Fh = problem_finest.cost( Wh );
Gh = problem_finest.rgrad( Wh );
norm_Gh = problem_finest.M.norm( Wh, Gh );

stat.var_type = [ stat.var_type, 1 ];
stat.vec_cost = [ stat.vec_cost, Fh ];
stat.vec_gradnorm = [ stat.vec_gradnorm, norm_Gh ];

outer.cost = Fh;
outer.gradnorm = norm_Gh;
outer.time = 0;

if pars_RMGLS.verbosity >= 2
    fprintf( 'iter\t        cost val\t    grad.norm\n' );
    fprintf( '%5d\t%+.16e\t%.8e\n', 0, Fh, norm_Gh );
end

% The shared coarse start can already meet the SACE target.
if strcmp( pars_RMGLS.problem_type, 'SACE' ) && norm_Gh <= pars_RMGLS.eps_cvg
    output = struct( 'msg', 'first order optimal', 'exit', 0, 'iter', 0, ...
        'cost', Fh, 'gradnorm', norm_Gh, 'time', toc( t_start ), 'cycle', [ ] );
    return
end

output.msg = 'maximum number of RMGLS iterations reached';
output.exit = 1;


for iter = 1:pars_RMGLS.mgiter

    [ Wh, ~, cycle_output, stat ] = RMGLS_cycle_original( ...
        Wh, [ ], options_sd_pre, options_sd_post, ...
        options_tr, options_ls, pars_RMGLS, stat, Gamma_h, Precomputed );

    Fh = problem_finest.cost( Wh );
    Gh = problem_finest.rgrad( Wh );
    norm_Gh = problem_finest.M.norm( Wh, Gh );

    outer.cost( end+1 ) = Fh;
    outer.gradnorm( end+1 ) = norm_Gh;
    outer.time( end+1 ) = toc( t_start );

    if pars_RMGLS.verbosity >= 2
        fprintf( '%5d\t%+.16e\t%.8e\n', iter, Fh, norm_Gh );
    end

    if norm_Gh < pars_RMGLS.eps_cvg
        output.msg = 'first order optimal';
        output.exit = 0;
        break
    end
end

output.iter = iter;
output.cost = Fh;
output.gradnorm = norm_Gh;
output.time = toc( t_start );
output.cycle = cycle_output;

end
