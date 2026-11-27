function [ X0 ] = getAllenCahnInitialPoint( n, K, initial_amplitude )

% function [ X0 ] = getAllenCahnInitialPoint( n, K, initial_amplitude )
% Purpose: Builds a rank-K sine-mode start with a positive leading mode.

if nargin < 3
    initial_amplitude = 0.8;
end
h = 1/( n-1 );
grid = ( 0:h:1 )';
% Prefer odd modes, then use even modes when the rank requires them.
modes = [ 1:2:n-2, 2:2:n-2 ];
modes = modes( 1:K );
basis = sin( pi*grid*modes );
[ Qinner, R ] = qr( basis( 2:end-1, : ), 0 );
Q = [ zeros( 1, K ); Qinner; zeros( 1, K ) ];
amplitudes = 0.01./modes.^2;
amplitudes( 1 ) = initial_amplitude;
[ Ucore, Score, Vcore ] = svd( R*diag( amplitudes )*R', 'econ' );
X0 = struct( 'U', Q*Ucore, 'S', Score, 'V', Q*Vcore );
end
