function [ problem_type ] = normalizeProblemType( problem_type )

% function [ problem_type ] = normalizeProblemType( problem_type )
% Purpose: Returns the canonical physical model identifier.
% Created:     Not recorded
% Last change: 2026.11.04

%   Nov 4, 2026:
%       Recognise aliases for the stationary Allen-Cahn equation.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

%   NPDE denotes the cubic model.
%   New output and reference names should use the returned identifier.

assert( ( ischar( problem_type ) && isrow( problem_type ) ) || ...
    ( isstring( problem_type ) && isscalar( problem_type ) ), ...
    'ProblemType:Input', 'The problem type must be a text scalar.' );
switch lower( strtrim( char( problem_type ) ) )
    case 'lyap'
        problem_type = 'LYAP';
    case 'npde'
        problem_type = 'NPDE';
    case {'allen_cahn', 'allen-cahn', 'ac', 'ace', 'sace'}
        problem_type = 'SACE';
    otherwise
        error( 'ProblemType:Unknown', ...
            'Choose LYAP, NPDE, or SACE.' );
end
end
