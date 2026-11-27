function [ label ] = getProblemPlotLabel( problem_type )

% function [ label ] = getProblemPlotLabel( problem_type )
% Purpose: Formats problem names for plot text without changing model IDs.
% Created:     2026.10.26
% Last change: 2026.11.04

label = strrep( getProblemOutputName( problem_type ), '_', ' ' );
end
