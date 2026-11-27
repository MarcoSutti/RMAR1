function [ Gamma_h, Precomputed ] = precomputeAhGammahL( pars_ML, problem_type, verbosity, sace_forcing )

% function [ Gamma_h, Precomputed ] = precomputeAhGammahL( pars_ML, problem_type, verbosity, sace_forcing )
% Purpose: Precomputes L, Ah, and Gamma_h for all the levels of the
%          hierarchy.

% Input:
%   pars_ML     : multilevel hierarchy parameters
%   problem_type: canonical model identifier or an accepted alias
%   verbosity   : verbosity level for diagnostic output
%   sace_forcing: optional SACE load, 'zero' (default) or 'NPDE'
%
% Output:
%   Gamma_h     : right-hand-side data on all levels
%   Precomputed : level-dependent precomputed operators

% Created:     2026.05.18
% Last change: 2026.11.04

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   May 18, 2026:
%       Created.

model = getProblemModel( problem_type );
rhs_struct = model.rhs_struct;
if nargin >= 4
    sace_forcing = validatestring( sace_forcing, {'zero', 'NPDE'} );
    if strcmp( sace_forcing, 'NPDE' )
        assert( strcmp( model.problem_type, 'SACE' ), ...
            'RMAR1:SACEForcing', 'The NPDE load selector is available only for SACE.' );
        rhs_struct = @RHS_NPDE_struct;
    end
end

if verbosity >= 1
    fprintf( '+--------------------------------------------------------------+\n' );
    fprintf( '|        Precompute Gamma_h, Ah and L for all levels...        |\n' );
    fprintf( '+--------------------------------------------------------------+\n' );
end

% Pre-allocate structs:
Gamma_h = struct( 'U', {}, 'S', {}, 'V', {} );
Precomputed = struct( 'L', {}, 'Ah', {} );

k = 0;

for i = pars_ML.lev_coarsest:pars_ML.lev_finest

    k = k + 1;
    
    n_h = 2^i + 1;
    h = 1/( n_h-1 );
    
    %----------------------------------------------------------------------
    % Create matrix L in sparse format
    % The matrix L is used to calculate forward finite differences of the
    % first derivatives
    B = [ -ones( n_h, 1 ), [ 0; ones( n_h-1, 1 ) ] ];
    d = [ 0, 1 ];    
    Precomputed( k ).L = ( 1/h )*spdiags( B, d, n_h, n_h );
    
    % The discretized minus Laplacian (without the prefactor 1/h^2) in sparse format:
    Precomputed( k ).Ah = spdiags( ones( n_h, 1 ) * [ -1 2 -1 ], -1:1, n_h, n_h );
    %----------------------------------------------------------------------
    
    Gamma_h_lev_i = rhs_struct( h );

    Gamma_h( k ).U = Gamma_h_lev_i.U;
    Gamma_h( k ).S = Gamma_h_lev_i.S;
    Gamma_h( k ).V = Gamma_h_lev_i.V;
    
end

end
