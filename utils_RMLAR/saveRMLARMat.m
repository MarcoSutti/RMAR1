function saveRMLARMat( file, data )

% function saveRMLARMat( file, data )
% Purpose: Saves named variables to a new MAT file before replacing the
%          destination, retaining the staged results if publication fails.
% Created:     2026.10.26
% Last change: 2026.10.26

% data is a scalar structure whose fields are the MAT variable names.
% The stage is created in the destination folder so the final move stays
% on the same filesystem. Existing files are never opened by SAVE.

assert( ( ischar( file ) && isrow( file ) ) || ...
    ( isstring( file ) && isscalar( file ) && ~ismissing( file ) ), ...
    'RMLAR:MATPath', 'The MAT filename must be a text scalar.' );
assert( isstruct( data ) && isscalar( data ), ...
    'RMLAR:MATPayload', 'MAT variables must be supplied in a scalar structure.' );
file = char( file );
[ directory, ~, extension ] = fileparts( file );
assert( strcmpi( extension, '.mat' ), ...
    'RMLAR:MATPath', 'The destination must have a .mat extension.' );
if isempty( directory )
    directory = pwd;
    file = fullfile( directory, file );
end
assert( isfolder( directory ), ...
    'RMLAR:MATDirectory', 'MAT destination folder does not exist: %s.', directory );
staged_file = [ tempname( directory ), '.mat' ];
try
    save( staged_file, '-struct', 'data' );
catch exception
    failure = MException( 'RMLAR:MATStage', ...
        'Unable to stage MAT results for %s. Staging path: %s.', file, staged_file );
    failure = addCause( failure, exception );
    throw( failure );
end

message = '';
for attempt = 1:3
    try
        [ ok, message ] = movefile( staged_file, file, 'f' );
        if ok
            return
        end
    catch exception
        message = exception.message;
    end
    if attempt < 3
        pause( 0.2 );
    end
end
error( 'RMLAR:MATPublish', ...
    [ 'Unable to replace MAT file %s. The newly computed results remain ' ...
      'in %s. Original publication error: %s' ], file, staged_file, message );
end
