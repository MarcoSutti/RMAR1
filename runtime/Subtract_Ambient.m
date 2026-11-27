function [ C ] = Subtract_Ambient( A, B )

% function [ C ] = Subtract_Ambient( A, B )
% Purpose: Computes A - B for ambient matrices in factored form U*S*V'.
% Created:     30.05.2019
% Last change: 2026.10.21

%   Oct 21, 2026:
%       Matched the function signature formatting and removed redundant
%       function-name headings.
%       Previous last-change date recorded in this file: 01.04.2020.

%   April 1, 2020:
%       Use blkdiag to assemble the core matrix C.S.

C.U = [ A.U, B.U ];
C.S = blkdiag( A.S, -B.S );
C.V = [ A.V, B.V ];

end