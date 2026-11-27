function [ hierarchy ] = buildRMAR1Problems( ...
    hierarchy, problem_type, Gamma_h, Precomputed )

% function [ hierarchy ] = buildRMAR1Problems( ...
%     hierarchy, problem_type, Gamma_h, Precomputed )
% Purpose: Defines the physical cost, Euclidean derivatives, and Riemannian
%          gradient on every level of the RMAR1 hierarchy.
% Created:     2026.09.10
% Last change: 2026.11.12

%   Nov 12, 2026:
%       Share bounded exact LYAP gradient and decrease caches on each level.
%
%   Nov 4, 2026:
%       Add stable physical cost differences for the stationary Allen-Cahn equation.

%   Oct 27, 2026:
%       Supply stable physical cost differences for standard accuracy solves.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.10.

% Define the physical optimization problem on every level of the RMAR1
% hierarchy.
%
% For each level, the function associates the appropriate cost function,
% Euclidean gradient, Euclidean Hessian and Riemannian gradient with the
% fixed-rank manifold already stored in the hierarchy.
%
% Input:
%   hierarchy    : RMAR1 multilevel hierarchy
%   problem_type : canonical model identifier or an accepted alias
%   Gamma_h      : precomputed problem data on all levels
%   Precomputed  : additional precomputed problem quantities
%
% Output:
%   hierarchy : hierarchy with the field .problem defined on every level

model = getProblemModel( problem_type );
num_levels = numel( hierarchy );

for j = 1:num_levels

    problem_j = struct( );
    % Parameters and manifold associated with the current level.
    pars_j = hierarchy( j ).pars;
    pars_j.problem_type = model.problem_type;
    hierarchy( j ).pars.problem_type = model.problem_type;
    if strcmp( model.problem_type, 'SACE' )
        validateattributes( pars_j.epsilon, {'numeric'}, ...
            {'scalar', 'real', 'finite', 'positive'}, mfilename, 'pars.epsilon' );
    end

    problem_j.M = hierarchy( j ).M;

    problem_j.cost = @( X ) model.cost_from_struct( X, pars_j, Gamma_h, Precomputed );
    problem_j.egrad = @( X ) model.egrad_from_struct( X, pars_j, Gamma_h, Precomputed );
    problem_j.ehess = @( X, H ) model.ehess_from_struct( X, H, pars_j, Precomputed );

    % Riemannian gradient.
    problem_j.rgrad = @( X ) ...
        problem_j.M.egrad2rgrad( X, problem_j.egrad( X ) );

    physical = problem_j;
    Ah = Precomputed( j ).Ah;
    if strcmp( model.problem_type, 'LYAP' )
        [ problem_j.stable_costdiff, problem_j.egrad ] = makeLYAPStableDecrease( physical, Ah );
        problem_j.stable_costdiff_factors = problem_j.stable_costdiff;
        egrad = problem_j.egrad;
        M = problem_j.M;
        problem_j.rgrad = @( X ) M.egrad2rgrad( X, egrad( X ) );
    elseif strcmp( model.problem_type, 'NPDE' )
        lambda = pars_j.lambda;
        problem_j.stable_costdiff = ...
            @( X, Y ) rmar1NPDEStableDecrease( physical, Ah, lambda, X, Y );
    elseif strcmp( model.problem_type, 'SACE' )
        epsilon = pars_j.epsilon;
        problem_j.stable_costdiff = ...
            @( X, Y ) rmar1AllenCahnStableDecrease( physical, Ah, epsilon, X, Y );
    else
        error( 'RMAR1:Problem', 'No stable cost difference is defined for %s.', model.problem_type );
    end

    hierarchy( j ).problem = problem_j;

end

end
