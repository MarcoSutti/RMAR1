function [ stat ] = rmar1RecordCoarseStop( stat, status, metadata, trace )

% function [ stat ] = rmar1RecordCoarseStop( stat, status, metadata, trace )
% Purpose: Appends the stopping status, work metadata, and trace of a
%          fixed-anchor coarse solve to the RMAR1 statistics.
% Created:     Not recorded
% Last change: 2026.11.12

%   Nov 12, 2026:
%       Combine fixed-leaf and accuracy-intermediate audit metadata.

%   Oct 26, 2026:
%       Preserve the tested gradient and criterion reference in each record.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.

% Records include failed safety-limited solves, which are never reported as
% satisfying (3.12). The status identifies the tested Riemannian gradient;
% pullback norms are diagnostic only. No points or closures are retained.

if nargin < 4
    trace = status;
end
if ~isfield( stat, 'coarse_stop' )
    stat.coarse_stop.records = struct( [ ] );
    stat.coarse_stop.trace = {};
end
record = status;
names = fieldnames( metadata );
for j = 1:numel( names )
    record.( names{j} ) = metadata.( names{j} );
end
record.solve_id = numel( stat.coarse_stop.records ) + 1;
if isempty( stat.coarse_stop.records )
    stat.coarse_stop.records = record;
else
    if ~isequal( fieldnames( record ), fieldnames( stat.coarse_stop.records ) )
        missing = setdiff( fieldnames( record ), fieldnames( stat.coarse_stop.records ) );
        for j = 1:numel( missing )
            [ stat.coarse_stop.records.( missing{j} ) ] = deal( [ ] );
        end
        missing = setdiff( fieldnames( stat.coarse_stop.records ), fieldnames( record ) );
        for j = 1:numel( missing )
            record.( missing{j} ) = [ ];
        end
    end
    record = orderfields( record, stat.coarse_stop.records( 1 ) );
    stat.coarse_stop.records( end+1 ) = record;
end
stat.coarse_stop.trace{end+1} = trace;
end
