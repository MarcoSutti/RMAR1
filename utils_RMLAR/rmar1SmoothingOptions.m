function [ options ] = rmar1SmoothingOptions( options, pars, lambda_smooth )

% function [ options ] = rmar1SmoothingOptions( options, pars, lambda_smooth )
% Purpose: Continues the separate smoothing state with the MAR1 acceptance
%          thresholds and the same three-case regularization update.
% Created:     2026.11.13

options.lambda_0 = lambda_smooth;
for name = {'lambda_min', 'eta_1', 'eta_2', 'gamma_1', 'gamma_2', 'gamma_3'}
    options.( name{1} ) = pars.( name{1} );
end
end
