function [ seed, stat ] = rmar1SeedRecursiveSolve( pars, stat, idx_lev, lambda_in )

% Purpose: Selects a new recursive-solve seed and records passive counters.
% Created:     2026.11.17

[ seed, info ] = rmar1RecursiveWarmStart( pars, stat, idx_lev, lambda_in );
if ~isfield( stat, 'recursive_warm_start' )
    n = idx_lev;
    if isfield( stat, 'lambda_level' )
        n = max( n, numel( stat.lambda_level ) );
    end
    stat.recursive_warm_start = struct( 'calls', zeros( 1, n ), ...
        'below_default', zeros( 1, n ), 'parent_bound_active', zeros( 1, n ), ...
        'min_seed', Inf( 1, n ), 'max_seed', zeros( 1, n ), 'last_seed', NaN( 1, n ) );
end
q = stat.recursive_warm_start;
if numel( q.calls )<idx_lev
    added = ( numel( q.calls )+1 ):idx_lev;
    q.calls( added ) = 0;
    q.below_default( added ) = 0;
    q.parent_bound_active( added ) = 0;
    q.min_seed( added ) = Inf;
    q.max_seed( added ) = 0;
    q.last_seed( added ) = NaN;
end
q.calls( idx_lev ) = q.calls( idx_lev )+1;
q.below_default( idx_lev ) = q.below_default( idx_lev )+( seed<pars.lambda_0 );
q.parent_bound_active( idx_lev ) = q.parent_bound_active( idx_lev )+( lambda_in>info.previous );
q.min_seed( idx_lev ) = min( q.min_seed( idx_lev ), seed );
q.max_seed( idx_lev ) = max( q.max_seed( idx_lev ), seed );
q.last_seed( idx_lev ) = seed;
stat.recursive_warm_start = q;
end
