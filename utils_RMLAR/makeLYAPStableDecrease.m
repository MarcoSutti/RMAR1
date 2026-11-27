function [ evaluate, egrad ] = makeLYAPStableDecrease( physical, Ah )

% Purpose: Shares exact LYAP gradients, decreases and matching displacements.
% Created:     2026.11.12
% Last change: 2026.11.12

% The optional third decrease output reuses the already computed displacement;
% no additional geometry-cache lookup is needed.
% Each callback owns fixed physical data. Cache equality is exact, so nearby
% points and changed factor gauges still use the stable difference formula.
points = cell( 1, 2 );
gradients = cell( 1, 2 );
next_gradient = 1;
starts = cell( 1, 2 );
ends = cell( 1, 2 );
decreases = zeros( 1, 2 );
norms = zeros( 1, 2 );
differences = cell( 1, 2 );
next_decrease = 1;
originalGradient = physical.egrad;
egrad = @cachedGradient;
physical.egrad = egrad;
evaluate = @cachedDecrease;

    function [ E ] = cachedGradient( X )
        for index = 1:2
            if ~isempty( points{index} ) && samePoint( points{index}, X )
                E = gradients{index};
                next_gradient = 3-index;
                return
            end
        end
        E = originalGradient( X );
        points{next_gradient} = X;
        gradients{next_gradient} = E;
        next_gradient = 3-next_gradient;
    end

    function [ decrease, delta_norm, D ] = cachedDecrease( X, Y )
        for index = 1:2
            if ~isempty( starts{index} ) && samePair( starts{index}, ends{index}, X, Y )
                decrease = decreases( index );
                delta_norm = norms( index );
                D = differences{index};
                next_decrease = 3-index;
                return
            end
        end
        [ decrease, delta_norm, D ] = rmar1LYAPStableDecrease( physical, Ah, X, Y );
        starts{next_decrease} = X;
        ends{next_decrease} = Y;
        decreases( next_decrease ) = decrease;
        norms( next_decrease ) = delta_norm;
        differences{next_decrease} = D;
        next_decrease = 3-next_decrease;
    end
end

function [ equal ] = samePoint( X, Y )
equal = isequal( X.S, Y.S ) && isequal( X.U, Y.U ) && isequal( X.V, Y.V );
end

function [ equal ] = samePair( A, B, X, Y )
% Reject changed small cores before comparing the tall endpoint factors.
equal = isequal( A.S, X.S ) && isequal( B.S, Y.S ) && ...
    isequal( A.U, X.U ) && isequal( A.V, X.V ) && ...
    isequal( B.U, Y.U ) && isequal( B.V, Y.V );
end
