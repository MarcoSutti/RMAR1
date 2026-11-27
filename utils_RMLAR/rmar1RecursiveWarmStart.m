function [ seed, info ] = rmar1RecursiveWarmStart( pars, stat, idx_lev, lambda_in )

% Purpose: Seeds a NEW recursive MAR1 solve from its learned level value,
%          retaining the parent model parameter as a lower bound.
% Created:     2026.11.17
% Never call this to replace explicit continuation within the SAME model.

validateattributes( idx_lev, {'numeric'}, {'scalar', 'integer', 'positive'} );
validateattributes( pars.lambda_0, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( pars.lambda_min, {'numeric'}, {'scalar', 'real', 'finite', 'positive'} );
validateattributes( lambda_in, {'numeric'}, {'scalar', 'real', 'finite', 'nonnegative'} );
previous = pars.lambda_0;
source = 'default';
if isfield( stat, 'lambda_level' ) && numel( stat.lambda_level )>=idx_lev
    candidate = stat.lambda_level( idx_lev );
    if isnumeric( candidate ) && isreal( candidate ) && isfinite( candidate ) && candidate>0
        previous = candidate;
        source = 'learned';
    end
end
seed = max( [ pars.lambda_min, lambda_in, previous ] );
info = struct( 'source', source, 'previous', previous, 'parent', lambda_in, 'seed', seed );
end
