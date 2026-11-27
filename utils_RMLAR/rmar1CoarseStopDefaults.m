function [ pars ] = rmar1CoarseStopDefaults( pars )

% function [ pars ] = rmar1CoarseStopDefaults( pars )
% Purpose: Requires fixed-model Riemannian accuracy by default; fixed
%          budgets remain an explicitly selected experimental policy.
% Created:     2026.10.27
% Last change: 2026.11.13


%   Nov 12, 2026:
%       Allow intermediate-only accuracy while retaining all-level defaults.
% RMAR1 reduction factors follow the manuscript's three-case update.
if ~isfield( pars, 'gamma_2' )
    pars.gamma_2 = 0.3;
    if isfield( pars, 'gamma_1' )
        pars.gamma_2 = min( pars.gamma_2, pars.gamma_1 );
    end
end
validateattributes( pars.gamma_2, {'numeric'}, {'scalar', 'real', 'finite', 'positive', '<', 1} );
if isfield( pars, 'gamma_1' )
    validateattributes( pars.gamma_1, {'numeric'}, {'scalar', 'real', 'finite', '>=', pars.gamma_2, '<', 1} );
end
if isfield( pars, 'gamma_3' )
    validateattributes( pars.gamma_3, {'numeric'}, {'scalar', 'real', 'finite', '>', 1} );
end

if ~isfield( pars, 'coarse_stop' )
    pars.coarse_stop = struct( );
end
cfg = pars.coarse_stop;
assert( isstruct( cfg ) && isscalar( cfg ), ...
    'CoarseStop:Config', 'coarse_stop must be a scalar structure.' );
defaults = struct( 'mode', 'accuracy', 'theta_H', 0.1, 'accuracy_scope', 'all', ...
    'max_inner_cycles', Inf, 'max_arc_iterations', Inf, ...
    'max_rar1_iterations', Inf, 'inner_maxtime', Inf, ...
    'min_core_rcond', 0, 'chart_relative_radius', Inf, ...
    'coarsest_solver', 'RAR1', 'rar1_options', struct( ), ...
    'chart_failure_policy', 'reject', 'use_stable_models', true );
names = fieldnames( defaults );
for j = 1:numel( names )
    if ~isfield( cfg, names{j} )
        cfg.( names{j} ) = defaults.( names{j} );
    end
end
assert( ( ischar( cfg.mode ) && isrow( cfg.mode ) ) || ...
    ( isstring( cfg.mode ) && isscalar( cfg.mode ) ), ...
    'CoarseStop:Mode', 'Use fixed or accuracy coarse stopping.' );
cfg.mode = char( cfg.mode );
% Normalize the historical mode name when reading saved runs.
if strcmp( cfg.mode, 'riemannian' )
    cfg.mode = 'accuracy';
end
assert( ismember( cfg.mode, {'fixed', 'accuracy'} ), ...
    'CoarseStop:Mode', 'Use fixed or accuracy coarse stopping; legacy pullback runs require their saved source snapshot.' );
assert( isnumeric( cfg.theta_H ) && isreal( cfg.theta_H ) && ...
    isscalar( cfg.theta_H ) && isfinite( cfg.theta_H ) && cfg.theta_H > 0, ...
    'CoarseStop:Theta', 'theta_H must be positive and finite.' );
assert( ( ischar( cfg.accuracy_scope ) && isrow( cfg.accuracy_scope ) ) || ...
    ( isstring( cfg.accuracy_scope ) && isscalar( cfg.accuracy_scope ) ), ...
    'CoarseStop:Scope', 'accuracy_scope must be all or intermediate.' );
cfg.accuracy_scope = char( cfg.accuracy_scope );
assert( ismember( cfg.accuracy_scope, {'all', 'intermediate'} ), ...
    'CoarseStop:Scope', 'accuracy_scope must be all or intermediate.' );
pars.coarse_stop = cfg;
end
