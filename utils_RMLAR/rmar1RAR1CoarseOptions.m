function [ options ] = rmar1RAR1CoarseOptions( lambda_in, pars, cfg )

% function [ options ] = rmar1RAR1CoarseOptions( lambda_in, pars, cfg )
% Purpose: Builds the common RAR1 coarse-solver parameters for either
%          stopping policy using the common initial adaptive parameter.
% Created:     Not recorded
% Last change: 2026.11.13

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% The fixed coarse objective is unchanged; lambda_0 is the independent
% inner-solver seed, initialized at the common pars.lambda_0.
% An explicit lambda_0 must agree with that value for every recursive call.

pars = rmar1CoarseStopDefaults( pars );
options = struct( 'lambda_0', pars.lambda_0, 'lambda_min', pars.lambda_min, ...
    'eta_1', pars.eta_1, 'eta_2', pars.eta_2, 'gamma_1', pars.gamma_1, ...
    'gamma_2', pars.gamma_2, 'gamma_3', pars.gamma_3, 'verbosity', pars.verbosity );
if isfield( cfg, 'rar1_options' )
    assert( ~isfield( cfg.rar1_options, 'lambda_0' ) || ...
        isequal( cfg.rar1_options.lambda_0, pars.lambda_0 ), ...
        'CoarseStop:CommonLambda0', ...
        'Set pars.lambda_0 for the common initial parameter; rar1_options.lambda_0 must match it.' );
    names = fieldnames( cfg.rar1_options );
    for j = 1:numel( names )
        if ismember( names{j}, {'lambda_min', 'eta_1', 'eta_2', 'gamma_1', 'gamma_2', 'gamma_3'} )
            assert( isequaln( cfg.rar1_options.( names{j} ), pars.( names{j} ) ), ...
                'CoarseStop:CommonParameters', 'Set pars.%s for the common recursive algorithm.', names{j} );
        end
        options.( names{j} ) = cfg.rar1_options.( names{j} );
    end
end
end
