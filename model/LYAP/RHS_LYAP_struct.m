function [ Gamma ] = RHS_LYAP_struct( h )

% function [ Gamma ] = RHS_LYAP_struct( h )
% Purpose: Computes the rank-five right-hand side of the LYAP problem in
%          factorised format.
% Created:     11.06.2019
% Last change: 2026.10.24

x = ( 0:h:1 )';
y = ( 0:h:1 )';

% Five weighted separable modes define the right-hand side.
Gamma.U = [ exp( x ).*sin( pi*x ), exp( x ).*sin( 2*pi*x ), exp( x ).*sin( 3*pi*x ), exp( x ).*sin( 4*pi*x ), exp( x ).*sin( 5*pi*x ) ];
Gamma.S = diag( [ 1, 2, 4, 8, 16 ] );
Gamma.V = [ exp( -2*y ).*sin( pi*y ), exp( -2*y ).*sin( 2*pi*y ), exp( -2*y ).*sin( 3*pi*y ), exp( -2*y ).*sin( 4*pi*y ), exp( -2*y ).*sin( 5*pi*y ) ];

end
