function [ file ] = computeNPDEFullReference( )

% Computes the level-10 full-space reference for the cubic NPDE with lambda 10.
root = fileparts( fileparts( mfilename( 'fullpath' ) ) );
directory = fullfile( root, 'reference_solutions' );
file = fullfile( directory, 'NPDE_Xref_full_lev_10_lambda_10.mat' );
if isfile( file )
    return;
end

saved_rng = rng;
saved_threads = maxNumCompThreads( 1 );
cleanup = onCleanup( @( ) restoreSession( saved_rng, saved_threads ) );
rng( 1, 'twister' );
lev = 10;
n = 2^lev+1;
levels = struct( 'lev_finest', lev, 'lev_coarsest', lev, 'sigma', 1/2 );
parameters = struct( 'problem_type', 'NPDE', 'lambda', 10, 'lev', lev, 'lev_coarsest', lev );
[ Gamma_h, Precomputed ] = precomputeAhGammahL( levels, parameters.problem_type, 0 );
model = getProblemModel( parameters.problem_type );
problem.M = euclideanfactory( n, n );
problem.cost = @( X ) model.cost( X, parameters, Gamma_h, Precomputed );
problem.egrad = @( X ) model.egrad( X, parameters, Gamma_h, Precomputed );
problem.ehess = @( X, H ) model.ehess( X, H, parameters, Precomputed );
spectrum = 4*sin( pi*( 1:n-2 )'/( 2*( n-1 ) ) ).^2;
denominator = spectrum+spectrum'+parameters.lambda/( n-1 )^2;
problem.precon = @( ~, H ) precondition( H, denominator );
options = struct( 'maxiter', 300, 'minstepsize', 1e-14, 'tolgradnorm', 1e-14, 'verbosity', 0 );
fprintf( 'Computing the full-space NPDE reference at level %d.\n', lev );
[ X, ~, info ] = trustregions( problem, zeros( n, n ), options );
X = Dirichlet_on_mat( X );
cost = problem.cost( X );
gradnorm = norm( problem.egrad( X ), 'fro' );
assert( isfinite( gradnorm ) && gradnorm<=1e-12 && isfinite( cost ) && cost~=0, ...
    'NPDEReference:Accuracy', 'The full-space reference gradient is %.8e (required <= 1e-12).', gradnorm );
metadata = struct( 'problem_type', parameters.problem_type, 'lambda', parameters.lambda, ...
    'lev', lev, 'n', n, 'solver', 'Manopt preconditioned trust-regions', 'options_tr', options );
reference = struct( 'X_ref_full', X, 'F_ref_full', cost, 'norm_X_ref_full', norm( X, 'fro' ), ...
    'gradnorm_ref_full', gradnorm, 'reference_info', metadata, 'info_tr', info );
if ~isfolder( directory )
    mkdir( directory );
end
saveRMLARMat( file, reference );
end

function [ Y ] = precondition( H, denominator )
% Invert the Dirichlet Laplacian plus the constant linear reaction term.
coefficients = sineTransformColumns( sineTransformColumns( H( 2:end-1, 2:end-1 ) )' )';
coefficients = coefficients./denominator;
Y = zeros( size( H ) );
Y( 2:end-1, 2:end-1 ) = sineTransformColumns( sineTransformColumns( coefficients )' )';
end

function restoreSession( saved_rng, saved_threads )
rng( saved_rng );
maxNumCompThreads( saved_threads );
end
