function [ terms ] = rmar1AppendCoherentTerm( problem, anchor, coefficient, lambda_k )

% function [ terms ] = rmar1AppendCoherentTerm( problem, anchor, coefficient, lambda_k )
% Purpose: Retains all inherited auxiliary model terms and appends the new
%          coherent linear correction and anchored quadratic regularization.
% Created:     2026.10.27
% Last change: 2026.10.27

% Auxiliary callbacks accept general ambient U*S*V' factors. In particular,
% they do not require orthonormal factors or a point of the manifold rank.
% This permits affine restriction without evaluating the physical objective
% at a lifted matrix that need not lie on the parent manifold.
% The correction coefficient itself must be tangent at anchor, as ensured
% by buildCoarseModel's explicit projection. General ambient ranks apply
% to the point/direction callback inputs, not to an unprojected correction.
previous = [ ];
count = 0;
if isfield( problem, 'coherent_terms' )
    previous = problem.coherent_terms;
    count = previous.count;
end
M = problem.M;
if isempty( previous )
    gradient = M.proj( anchor, coefficient );
    hessian = @( H ) M.lincomb( anchor, lambda_k, H );
    terms = rmar1CoherentQuadratic( M, anchor, 0, gradient, hessian, 1 );
    return
elseif isfield( previous, 'tangent_hess' ) && ...
        isfield( previous, 'anchor' ) && isequal( previous.anchor, anchor )
    % The restricted ancestors and the fresh regularizer share this anchor.
    % Their whole sum is one exact quadratic in these tangent coordinates.
    gradient = M.lincomb( anchor, 1, previous.gradient_at_anchor, ...
        1, M.proj( anchor, coefficient ) );
    previous_hessian = previous.tangent_hess;
    hessian = @( H ) appendHessian( M, anchor, previous_hessian, lambda_k, H );
    terms = rmar1CoherentQuadratic( M, anchor, previous.value_at_anchor, ...
        gradient, hessian, count+1 );
    return
end
% An arbitrary caller may append at another anchor. Preserve the general
% ambient callback composition when no common tangent representation exists.
terms.count = count + 1;
terms.cost = @( X ) auxiliaryCost( previous, M, anchor, coefficient, lambda_k, X );
terms.egrad = @( X ) auxiliaryGradient( previous, M, anchor, coefficient, lambda_k, X );
terms.hess = @( H ) auxiliaryHessian( previous, M, anchor, lambda_k, H );
terms.stable_costdiff = @( X, Y, varargin ) auxiliaryDecrease( ...
    previous, M, anchor, coefficient, lambda_k, X, Y, varargin{:} );
end

function [ value ] = auxiliaryCost( previous, M, anchor, coefficient, lambda_k, X )
D = differenceFactors( anchor, X );
step = M.proj( anchor, D );
value = innerFactors( coefficient, D ) + ( lambda_k/2 )*M.norm( anchor, step )^2;
if ~isempty( previous )
    value = value + previous.cost( X );
end
end

function [ G ] = auxiliaryGradient( previous, M, anchor, coefficient, lambda_k, X )
D = differenceFactors( anchor, X );
step = M.proj( anchor, D );
P = M.tangent2ambient( anchor, step );
G = sumFactors( coefficient, P, lambda_k );
if ~isempty( previous )
    G = sumFactors( previous.egrad( X ), G, 1 );
end
end

function [ E ] = auxiliaryHessian( previous, M, anchor, lambda_k, H )
step = M.proj( anchor, H );
E = M.tangent2ambient( anchor, step );
E.S = lambda_k*E.S;
if ~isempty( previous )
    E = sumFactors( previous.hess( H ), E, 1 );
end
end

function [ decrease, delta_norm ] = auxiliaryDecrease( ...
    previous, M, anchor, coefficient, lambda_k, X, Y, D )
if nargin < 8
    D = differenceFactors( X, Y );
end
% For a quadratic, q(X)-q(Y)=-<grad q(X),D>-1/2<Hq D,D>.
% D may be supplied independently of X and Y to retain a tiny displacement
% when both points share a large affine lifting offset.
DX = differenceFactors( anchor, X );
PX = M.proj( anchor, DX );
PD = M.proj( anchor, D );
decrease = -innerFactors( coefficient, D ) - lambda_k* ...
    ( M.inner( anchor, PX, PD ) + 0.5*M.norm( anchor, PD )^2 );
if ~isempty( previous )
    decrease = decrease + previous.stable_costdiff( X, Y, D );
end
if nargout > 1
    [ ~, Ru ] = qr( D.U, 0 );
    [ ~, Rv ] = qr( D.V, 0 );
    delta_norm = norm( Ru*D.S*Rv', 'fro' );
end
end

function [ E ] = appendHessian( M, anchor, previous_hessian, lambda_k, H )
E = M.lincomb( anchor, 1, previous_hessian( H ), lambda_k, H );
end

function [ D ] = differenceFactors( X, Y )
if isequal( size( X.U ), size( Y.U ) ) && ...
        isequal( size( X.S ), size( Y.S ) ) && isequal( size( X.V ), size( Y.V ) )
    % Telescoping retains small differences of otherwise nearly equal factors.
    D.U = [ Y.U-X.U, X.U, X.U ];
    D.S = blkdiag( Y.S, Y.S-X.S, X.S );
    D.V = [ Y.V, Y.V, Y.V-X.V ];
else
    D = sumFactors( Y, X, -1 );
end
end

function [ Z ] = sumFactors( X, Y, alpha )
Z.U = [ X.U, Y.U ];
Z.S = blkdiag( X.S, alpha*Y.S );
Z.V = [ X.V, Y.V ];
end

function [ value ] = innerFactors( X, Y )
value = real( trace( X.S'*( X.U'*Y.U )*Y.S*( Y.V'*X.V ) ) );
end
