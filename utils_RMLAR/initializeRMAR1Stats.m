function [ stat ] = initializeRMAR1Stats( lev_finest )

% function [ stat ] = initializeRMAR1Stats( lev_finest )
% Purpose: Initializes the iteration statistics and level-dependent storage
%          used by the RMAR1 driver and recursive cycle.
% Created:     2026.09.10
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.10.

% Initialize the statistics structure used by the RMAR1 driver and
% recursive cycle.
%
% Input:
%   lev_finest : index of the finest level in the multilevel hierarchy
%
% Output:
%   stat : initialized structure containing RMAR1 iteration statistics

stat.var_type = [ ];
stat.vec_cost = [ ];
stat.vec_gradnorm = [ ];
stat.rel_err = [ ];
stat.norm_res = [ ];
stat.res_BW = [ ];

stat.rho = [ ];
stat.lambda = [ ];
stat.accepted = [ ];
stat.step_type = [ ];          % 0 = Taylor, 1 = recursive/coarse
stat.pred = [ ];
stat.ared = [ ];
stat.stepnorm = [ ];

% Fallback reason:
%   0 = recursive step
%   1 = coarse condition failed
%   2 = coarse prediction <= 0
%   3 = coarse direction is not descent
%   4 = fixed coarse chart exit; choose fine Taylor at unchanged lambda
stat.fallback_reason = [ ];

stat.coarse_pred = [ ];
stat.child_attempts = [ ];
stat.child_rejects = [ ];

% Iteration counters.
stat.iter_count = 0;
stat.iter_count_coarsest_lev = 0;

% The initial point belongs to the finest level.
stat.iter_count = stat.iter_count + 1;
stat.iter_hist( stat.iter_count, 1 ) = lev_finest;

% Initial multilevel cycle history.
stat.cycle_history = lev_finest;

end
