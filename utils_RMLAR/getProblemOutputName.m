function [ output_name ] = getProblemOutputName( problem_type )

% function [ output_name ] = getProblemOutputName( problem_type )
% Purpose: Returns the problem name to use in saved data and plot filenames.
% Created:     2026.11.22
% Last change: 2026.11.22

output_name = normalizeProblemType( problem_type );
end
