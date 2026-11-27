function [ X0 ] = getInitialPoint( n, K )

% function [ X0 ] = getInitialPoint( n, K )
% Purpose: Builds a random rank-K initial point in factorised format
%          satisfying homogeneous Dirichlet boundary conditions.
% Created:     2026.09.09
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.09.

% Build the initial rank-K point used by the RMAR1 driver.
%
% The left and right factors satisfy homogeneous Dirichlet boundary
% conditions.
%
% Input:
%   n : matrix dimension
%   K : prescribed rank
%
% Output:
%   X0 : initial point in factorized form, with fields U, S, V

Uin = qr_unique( randn( n-2, K ) );
Vin = qr_unique( randn( n-2, K ) );

X0.U = [ ...
    zeros( 1, K );
    Uin;
    zeros( 1, K ) ];

X0.V = [ ...
    zeros( 1, K );
    Vin;
    zeros( 1, K ) ];

X0.S = diag( sort( rand( K, 1 ), 'descend' ) );

end