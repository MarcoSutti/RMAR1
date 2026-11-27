function setupRMLARPath( root, manopt_root )

% Set the session path for the manuscript code and a separate Manopt 8.0 installation.
% From the release directory, use setupRMLARPath( [], '/path/to/manopt' )
% or run setupRMLARPath after adding Manopt 8.0 to the MATLAB path.

if nargin < 1 || isempty( root )
    root = fileparts( mfilename( 'fullpath' ) );
end
[ exists, attributes ] = fileattrib( root );
assert( exists && attributes.directory, 'RMLAR:ProjectRoot', 'Invalid release root.' );
root = attributes.Name;

if nargin >= 2 && ~isempty( manopt_root )
    toolbox = fullfile( manopt_root, 'manopt' );
    assert( isfile( fullfile( manopt_root, 'manopt_version.m' ) ) && isfolder( toolbox ), ...
        'RMLAR:ManoptPath', 'Specify the extracted Manopt 8.0 folder containing manopt_version.m.' );
    addpath( manopt_root, genpath( toolbox ), '-begin' );
end
assert( exist( 'manopt_version', 'file' ) == 2 && isequal( manopt_version( ), [ 8, 0, 0 ] ) && ...
    exist( 'StoreDB', 'class' ) == 8 && exist( 'euclideanlargefactory', 'file' ) == 2, ...
    'RMLAR:ManoptRequired', 'Install Manopt 8.0 and run setupRMLARPath( [], pathToManopt ).' );

folders = {'utils_RMLAR', 'model', 'manopt_adapters', 'reference_tools', 'runtime'};
active = {root};
for j = 1:numel( folders )
    directory = fullfile( root, folders{j} );
    if isfolder( directory )
        active{end+1} = genpath( directory ); %#ok<AGROW>
    end
end
addpath( strjoin( active, pathsep ), '-begin' );
assert( strcmpi( which( 'fixedrankembeddedfactory_modified' ), ...
    fullfile( root, 'manopt_adapters', 'fixedrankembeddedfactory_modified.m' ) ) && ...
    strcmpi( which( 'buildRMAR1Hierarchy' ), fullfile( root, 'utils_RMLAR', 'buildRMAR1Hierarchy.m' ) ), ...
    'RMLAR:ReleasePath', 'Select the release root as the MATLAB Current Folder before calling setup.' );
end
