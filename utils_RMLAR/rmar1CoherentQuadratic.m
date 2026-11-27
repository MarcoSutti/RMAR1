function [ terms ] = rmar1CoherentQuadratic( ...
    M, anchor, value_at_anchor, gradient_at_anchor, tangent_hess, count )

% function [ terms ] = rmar1CoherentQuadratic( ...
%     M, anchor, value_at_anchor, gradient_at_anchor, tangent_hess, count )
% Purpose: Evaluates an exact auxiliary quadratic in fixed-anchor tangent
%          coordinates without growing ambient low-rank factor cores.
% Created:     2026.10.27
% Last change: 2026.11.06

%   Nov 6, 2026:
%       Share the physical model's dense displacement on small grids.

%   Nov 3, 2026:
%       Share fixed-model Hessian actions across cost and gradient queries.

% q(X)=q(A)+<b,s>+<s,Q(s)>/2, with s=P_A(X-A). The operator Q and b are
% tangent vectors at A. General ambient factors remain valid callback inputs.
% Each fixed model keeps two point evaluations for repeated cost/gradient
% queries. Cache keys compare the actual factors; no trial is approximated.
cached_points = cell( 1, 2 );
cached_steps = cell( 1, 2 );
cached_curvatures = cell( 1, 2 );
cached_differences = cell( 1, 2 );
next_cache = 1;
terms.count = count;
terms.anchor = anchor;
terms.value_at_anchor = value_at_anchor;
terms.gradient_at_anchor = gradient_at_anchor;
terms.tangent_hess = tangent_hess;
terms.cost = @( X ) quadraticCost( ...
    M, anchor, value_at_anchor, gradient_at_anchor, X, @evaluatePoint );
terms.egrad = @( X ) quadraticGradient( ...
    M, anchor, gradient_at_anchor, X, @evaluatePoint );
terms.hess = @( H ) ambientHessian( M, anchor, tangent_hess, H );
terms.stable_costdiff = @( X, Y, varargin ) quadraticDecrease( ...
    M, anchor, gradient_at_anchor, tangent_hess, X, Y, @evaluatePoint, varargin{:} );

    function [ step, curvature, D ] = evaluatePoint( X )
        for index = 1:2
            if ~isempty( cached_points{index} ) && sameFactors( cached_points{index}, X )
                step = cached_steps{index};
                curvature = cached_curvatures{index};
                D = cached_differences{index};
                return
            end
        end
        D = differenceFactors( anchor, X );
        step = M.proj( anchor, D );
        curvature = tangent_hess( step );
        cached_points{next_cache} = X;
        cached_steps{next_cache} = step;
        cached_curvatures{next_cache} = curvature;
        cached_differences{next_cache} = D;
        next_cache = 3-next_cache;
    end
end

function [ value ] = quadraticCost( M, anchor, base_value, base_gradient, X, evaluatePoint )
if sameFactors( anchor, X )
    value = base_value;
    return
end
[ step, curvature ] = evaluatePoint( X );
value = base_value + M.inner( anchor, base_gradient, step ) + ...
    0.5*M.inner( anchor, step, curvature );
end

function [ G ] = quadraticGradient( M, anchor, base_gradient, X, evaluatePoint )
if sameFactors( anchor, X )
    gradient = base_gradient;
else
    [ ~, curvature ] = evaluatePoint( X );
    gradient = M.lincomb( anchor, 1, base_gradient, 1, curvature );
end
G = M.tangent2ambient( anchor, gradient );
end

function [ E ] = ambientHessian( M, anchor, hessian, H )
step = M.proj( anchor, H );
E = M.tangent2ambient( anchor, hessian( step ) );
end

function [ decrease, delta_norm ] = quadraticDecrease( ...
    M, anchor, base_gradient, hessian, X, Y, evaluatePoint, D )
if nargin < 8 && sameFactors( anchor, X )
    % Q(delta/2)=Q(delta)/2. Reuse Q(delta) in the gradient at Y.
    [ delta, curvature, D ] = evaluatePoint( Y );
    curvature = M.lincomb( anchor, 0.5, curvature );
else
    if nargin < 8
        D = differenceFactors( X, Y );
    end
    step = M.proj( anchor, differenceFactors( anchor, X ) );
    delta = M.proj( anchor, D );
    midpoint = M.lincomb( anchor, 1, step, 0.5, delta );
    % Q is linear and self-adjoint. One Hessian action supplies the full
    % quadratic difference, without subtracting nearby objective values.
    curvature = hessian( midpoint );
end
decrease = -M.inner( anchor, base_gradient, delta ) - ...
    M.inner( anchor, curvature, delta );
if nargout > 1
    [ ~, Ru ] = qr( D.U, 0 );
    [ ~, Rv ] = qr( D.V, 0 );
    delta_norm = norm( Ru*D.S*Rv', 'fro' );
end
end

function [ same ] = sameFactors( X, Y )
same = isequal( X.U, Y.U ) && isequal( X.S, Y.S ) && isequal( X.V, Y.V );
end

function [ D ] = differenceFactors( X, Y )
if isequal( size( X.U ), size( Y.U ) ) && ...
        isequal( size( X.S ), size( Y.S ) ) && isequal( size( X.V ), size( Y.V ) )
    if size( X.U, 1 ) <= 65 && size( X.V, 1 ) <= 65
        delta = rmar1SmallGridDifference( X, Y );
        D = struct( 'U', delta, 'S', eye( size( delta, 2 ) ), 'V', eye( size( delta, 2 ) ) );
        return
    end
    D.U = [ Y.U-X.U, X.U, X.U ];
    D.S = blkdiag( Y.S, Y.S-X.S, X.S );
    D.V = [ Y.V, Y.V, Y.V-X.V ];
else
    D.U = [ Y.U, X.U ];
    D.S = blkdiag( Y.S, -X.S );
    D.V = [ Y.V, X.V ];
end
end
