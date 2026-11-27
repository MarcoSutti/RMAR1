function [ Y ] = sineTransformColumns( B )

% Orthonormal DST-I of each real column, using an odd FFT extension.
% B maps from interior nodal coordinates to sine coefficients and back.
[ m, p ] = size( B );
Y = zeros( m, p );
for j = 1:128:p
    idx = j:min( j+127, p );
    block = B( :, idx );
    z = zeros( 1, numel( idx ) );
    spectrum = fft( [ z; block; z; -flipud( block ) ], [ ], 1 );
    Y( :, idx ) = -imag( spectrum( 2:m+1, : ) )/sqrt( 2*( m+1 ) );
end

end
