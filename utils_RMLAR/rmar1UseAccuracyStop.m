function [ enabled ] = rmar1UseAccuracyStop( cfg, idx_lev )

% Purpose: Selects accuracy stopping for a coarse level of a fixed hierarchy.
% Created:     2026.11.12
% Last change: 2026.11.12
%
% Index 1 is the coarsest grid. Missing scope retains historical all-level
% accuracy behavior; fixed mode always uses the ordinary solver budgets.
enabled = strcmp( cfg.mode, 'accuracy' );
if enabled && isfield( cfg, 'accuracy_scope' ) && ...
        strcmp( cfg.accuracy_scope, 'intermediate' )
    enabled = idx_lev > 1;
end
end
