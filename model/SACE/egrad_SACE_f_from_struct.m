function [ EG ] = egrad_SACE_f_from_struct( Wh, pars, Gamma_h, Precomputed )

% function [ EG ] = egrad_SACE_f_from_struct( Wh, pars, Gamma_h, Precomputed )
% Purpose: Computes the stationary Allen-Cahn Euclidean gradient in
%          factorised format using exact Hadamard products.
% Created:     2026.11.04
% Last change: 2026.11.04

%   The cubic Hadamard power represents w^3 exactly, without truncation.
%   Gamma_h = [ ] selects zero forcing. The output has fields U, S, V.

Wh = Dirichlet_on_struct( Wh );
n_h = size( Wh.U, 1 );
area = 1/( n_h-1 )^2;
idx = log2( n_h-1 ) - pars.lev_coarsest + 1;
Ah = Precomputed( idx ).Ah;

% Sparse identity cores avoid a dense k^3-by-k^3 nonlinear core.
Wh_nl = struct( 'U', Wh.U*Wh.S, 'S', speye( size( Wh.S, 2 ) ), 'V', Wh.V );
Wh_sq = getFactorizedHadamard( Wh_nl, Wh_nl );
Wh_cube = getFactorizedHadamard( Wh_sq, Wh_nl );

EG.U = [ ( pars.epsilon*Ah - area*speye( n_h ) )*Wh.U, ...
    Wh.U, Wh_cube.U ];
EG.S = blkdiag( Wh.S, pars.epsilon*Wh.S, area*Wh_cube.S );
EG.V = [ Wh.V, Ah*Wh.V, Wh_cube.V ];
if ~isempty( Gamma_h )
    EG.U = [ EG.U, Gamma_h( idx ).U ];
    EG.S = blkdiag( EG.S, -area*Gamma_h( idx ).S );
    EG.V = [ EG.V, Gamma_h( idx ).V ];
end
EG = Dirichlet_on_struct( EG );
end
