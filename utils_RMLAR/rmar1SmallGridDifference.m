function [ delta ] = rmar1SmallGridDifference( X, Y )

% function [ delta ] = rmar1SmallGridDifference( X, Y )
% Purpose: Computes a small-grid matrix difference in tangent/normal blocks,
%          keeping factor-gauge roundoff out of the normal displacement.
% Created:     2026.11.06
% Last change: 2026.11.06

same_shape = isequal( size( X.U ), size( Y.U ) ) && ...
    isequal( size( X.S ), size( Y.S ) ) && isequal( size( X.V ), size( Y.V ) );
if ~same_shape
    delta = Y.U*( Y.S*Y.V' )-X.U*( X.S*X.V' );
    return
elseif isequal( X.U, Y.U ) && isequal( X.V, Y.V )
    delta = X.U*( ( Y.S-X.S )*X.V' );
    return
end
ku = size( X.U, 2 );
kv = size( X.V, 2 );
tolerance = 100*eps*max( [ 1 ku kv ] );
if norm( X.U'*X.U-eye( ku ), 'fro' )>tolerance || ...
        norm( X.V'*X.V-eye( kv ), 'fro' )>tolerance
    % Auxiliary quadratics also accept general, nonorthonormal factors.
    delta = ( Y.U-X.U )*( Y.S*Y.V' ) + ...
        X.U*( ( Y.S-X.S )*Y.V' + X.S*( Y.V-X.V )' );
    return
end
left_difference = X.U'*( Y.U-X.U );
right_difference = X.V'*( Y.V-X.V );
left = eye( ku )+left_difference;
right = eye( kv )+right_difference;
normal_U = ( Y.U-X.U )-X.U*left_difference;
normal_V = ( Y.V-X.V )-X.V*right_difference;
normal_U = normal_U-X.U*( X.U'*normal_U );
normal_V = normal_V-X.V*( X.V'*normal_V );
core = left_difference*( Y.S*right' ) + ...
    ( Y.S-X.S )*right' + X.S*right_difference';
Up = normal_U*( Y.S*right' );
Vp = normal_V*( Y.S'*left' );
% The normal block is quadratic in the subspace changes. Assembling it
% separately avoids an O(eps*||X||) normal error in a tiny displacement.
delta = ( X.U*core+Up )*X.V' + X.U*Vp' + normal_U*( Y.S*normal_V' );
end
