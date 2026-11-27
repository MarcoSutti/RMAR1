function [ model ] = getProblemModel( problem_type )

% function [ model ] = getProblemModel( problem_type )
% Purpose: Selects the physical dense and factorised callbacks for LYAP, NPDE, and SACE.
% Created:     Not recorded
% Last change: 2026.11.04

%   Nov 4, 2026:
%       Register stationary Allen-Cahn equation callbacks.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

%   Callback signatures match the original dense and factored model APIs.

model.problem_type = normalizeProblemType( problem_type );
switch model.problem_type
    case 'LYAP'
        model.cost = @cost_LYAP_f;
        model.egrad = @egrad_LYAP_f;
        model.ehess = @ehess_LYAP_f;
        model.cost_from_struct = @cost_LYAP_f_from_struct;
        model.egrad_from_struct = @egrad_LYAP_f_from_struct;
        model.ehess_from_struct = @ehess_LYAP_f_from_struct;
        model.cost_psi = @cost_LYAP_psi;
        model.egrad_psi = @egrad_LYAP_psi;
        model.rhs_struct = @RHS_LYAP_struct;
    case 'NPDE'
        model.cost = @cost_NPDE_f;
        model.egrad = @egrad_NPDE_f;
        model.ehess = @ehess_NPDE_f;
        model.cost_from_struct = @cost_NPDE_f_from_struct;
        model.egrad_from_struct = @egrad_NPDE_f_from_struct;
        model.ehess_from_struct = @ehess_NPDE_f_from_struct;
        model.cost_psi = @cost_NPDE_psi;
        model.egrad_psi = @egrad_NPDE_psi;
        model.rhs_struct = @RHS_NPDE_struct;
    case 'SACE'
        model.cost = @cost_SACE_f;
        model.egrad = @egrad_SACE_f;
        model.ehess = @ehess_SACE_f;
        model.cost_from_struct = @cost_SACE_f_from_struct;
        model.egrad_from_struct = @egrad_SACE_f_from_struct;
        model.ehess_from_struct = @ehess_SACE_f_from_struct;
        model.cost_psi = @cost_SACE_psi;
        model.egrad_psi = @egrad_SACE_psi;
        model.rhs_struct = @RHS_SACE_struct;
end
end
