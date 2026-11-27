function [ stat ] = rmar1AuditFixedCoarseStop( stat, problem, anchor, X, ...
    idx_lev, lambda, iterations, accepted_iterations, child, hierarchy, cfg, elapsed )

% function [ stat ] = rmar1AuditFixedCoarseStop( stat, problem, anchor, X, ...
%     idx_lev, lambda, iterations, accepted_iterations, child, hierarchy, cfg, elapsed )
% Purpose: Records the final Riemannian-gradient accuracy status (3.12) of a fixed-budget
%          coarse solve without changing its stopping or acceptance
%          decisions.
% Created:     Not recorded
% Last change: 2026.10.26

%   Oct 26, 2026:
%       Audit the Riemannian-gradient criterion without changing fixed budgets.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% This does not change the baseline's stopping or acceptance decisions.

X = Dirichlet_on_struct( X );
status = rmar1CoarseStopStatus( problem, anchor, X, cfg.theta_H, cfg.min_core_rcond );
solver = 'RMAR1';
reason = 'fixed_cycles';
if idx_lev == 1
    if isfield( child, 'info_rar1' ) && ~isempty( child.info_rar1 )
        solver = 'RAR1';
        reason = child.msg;
        iterations = child.info_rar1( end ).iter;
        accepted_iterations = sum( [ child.info_rar1( 2:end ).accepted ] );
    else
        solver = 'ARC';
        reason = 'arc_native_stop';
        iterations = numel( child.info_rar2 ) - 1;
        accepted_iterations = sum( [ child.info_rar2( 2:end ).accepted ] );
    end
end
status.iteration = iterations;
metadata = struct( 'mode', 'fixed', 'level', hierarchy( idx_lev ).lev, ...
    'parent_level', hierarchy( idx_lev+1 ).lev, 'model_lambda', lambda, ...
    'solver', solver, 'iterations', iterations, ...
    'accepted_iterations', accepted_iterations, 'stop_reason', reason, ...
    'returned_candidate', true, 'elapsed_seconds', elapsed );
stat = rmar1RecordCoarseStop( stat, status, metadata );
end
