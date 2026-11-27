function [ reference ] = Driver_ComputeLYAPFullReferenceDirect( lev )

% function [ reference ] = Driver_ComputeLYAPFullReferenceDirect( lev )
% Purpose: Computes and saves the full-space LYAP reference solution by a
%          direct sine-transform solve with homogeneous Dirichlet boundary
%          conditions.
% Created:     15.09.2026
% Last change: 2026.10.24

%   The direct sine-transform solve runs during reference preparation,
%   outside the benchmark timers.
%
% On the interior m-by-m matrices, with the Frobenius inner product:
%   T*W + W*T = h^2*C,   T = tridiag(-1,2,-1),   m = 2^lev-1.
% T is symmetric positive definite. Its orthonormal eigenbasis is
%   Q(j,k) = sqrt(2/(m+1))*sin(pi*j*k/(m+1)).
% With lambda(k) = 4*sin(pi*k/(2*(m+1)))^2, the unique interior solution is
%   Z(j,k) = h^2*(Q'*C*Q)(j,k)/(lambda(j)+lambda(k)),  W = Q*Z*Q'.
% The full matrix has homogeneous Dirichlet boundary values.
% Q is symmetric; the normalized DST-I is its own inverse.
% FFT implementation requires no additional transform toolbox.
%
% Usage: reference = Driver_ComputeLYAPFullReferenceDirect( 11 );
% Keep this file in reference_tools/. Existing references are not replaced.
% Saved MAT variables are compatible with loadFullSpaceReference.m.

if nargin < 1 || isempty( lev )
    lev = 11;
end
validateattributes( lev, {'numeric'}, ...
    {'scalar', 'real', 'integer', 'finite', '>', 7} );
project_dir = fileparts( fileparts( mfilename( 'fullpath' ) ) );
if exist( fullfile( project_dir, 'utils_RMLAR', 'prepareRMAR1RMGLSCase.m' ), 'file' ) ~= 2
    error( 'LYAPDirect:Installation', 'Keep this file in reference_tools/.' );
end
old_path = path;
old_dir = pwd;
restore_session = onCleanup( @( ) restoreDirectSession( old_path, old_dir ) );
cd( project_dir );
setupRMLARPath( project_dir );

pars_problem.problem_type = 'LYAP';
pars_ML.lev_finest = lev;
pars_ML.lev_coarsest = lev;
pars_ML.sigma = 1/2;
n = 2^lev + 1;
m = n - 2;
h = 1/( n-1 );
acceptance_tol = 1e-12;
reference_directory = fullfile( project_dir, 'reference_solutions' );
file_path = fullfile( reference_directory, ...
    sprintf( 'LYAP_Xref_full_lev_%d.mat', lev ) );

if exist( file_path, 'file' ) == 2
    [ saved, loaded ] = loadFullSpaceReference( pars_problem, pars_ML, n );
    if ~loaded || ~isfinite( saved.gradnorm_ref_full ) || ...
            saved.gradnorm_ref_full > acceptance_tol
        error( 'LYAPDirect:ExistingReference', ...
            'Inspect the existing reference before replacing it: %s.', file_path );
    end
    reference.file_path = file_path;
    reference.cost = saved.F_ref_full;
    reference.gradnorm = saved.gradnorm_ref_full;
    reference.ready = true;
    fprintf( 'Existing full-space reference reused.\n' );
    return
end

[ Gamma_h, Precomputed ] = precomputeAhGammahL( pars_ML, 'LYAP', 1 );
A = Precomputed( 1 ).Ah( 2:end-1, 2:end-1 );
T = spdiags( ones( m, 1 )*[ -1 2 -1 ], -1:1, m, m );
if norm( A-T, 'fro' ) ~= 0
    error( 'LYAPDirect:Operator', ...
        'Direct DST solver requires the current tridiagonal Dirichlet operator.' );
end
G = Gamma_h( 1 );
U = G.U( 2:end-1, : );
V = G.V( 2:end-1, : );
t_start = tic;
lambda = 4*sin( pi*( 1:m )'/( 2*( m+1 ) ) ).^2;
% Transform the RHS factors first; no rank truncation is applied to W.
C_hat = ( sineTransformColumns( U ) * G.S ) * sineTransformColumns( V )';
Z = ( h^2*C_hat ) ./ bsxfun( @plus, lambda, lambda' );
Wi = sineTransformColumns( sineTransformColumns( Z )' )';
X_ref_full = zeros( n, n );
X_ref_full( 2:end-1, 2:end-1 ) = Wi;
wall_time = toc( t_start );
clear C_hat Z

% Validate using the current repository's physical cost and gradient.
pars_level.problem_type = 'LYAP';
pars_level.lev = lev;
pars_level.lev_coarsest = lev;
F_ref_full = cost_LYAP_f( X_ref_full, pars_level, Gamma_h, Precomputed );
grad = egrad_LYAP_f( X_ref_full, pars_level, Gamma_h, Precomputed );
gradnorm_ref_full = norm( grad, 'fro' );
norm_X_ref_full = norm( X_ref_full, 'fro' );
R = A*Wi + Wi*A - h^2*( U*G.S*V' );
scaled_residual = norm( R, 'fro' );
boundary_norm = norm( X_ref_full-Dirichlet_on_mat( X_ref_full ), 'fro' );
fprintf( '\nDirect full-space LYAP reference: level %d, n = %d.\n', lev, n );
fprintf( 'Cost: %+.16e.\nEuclidean gradient norm: %.8e.\n', ...
    F_ref_full, gradnorm_ref_full );
fprintf( 'Scaled Lyapunov residual: %.8e; boundary norm: %.8e.\n', ...
    scaled_residual, boundary_norm );
fprintf( 'Direct solve time: %.3f s (reference preparation only).\n', wall_time );
if ~isfinite( F_ref_full ) || ~isfinite( norm_X_ref_full ) || norm_X_ref_full <= 0 || ...
        ~isfinite( gradnorm_ref_full ) || gradnorm_ref_full > acceptance_tol || ...
        ~isfinite( scaled_residual ) || scaled_residual > acceptance_tol || ...
        boundary_norm ~= 0
    error( 'LYAPDirect:Accuracy', 'Reference checks failed; no reference saved.' );
end

reference_info.problem_type = 'LYAP';
reference_info.lev = lev;
reference_info.n = n;
reference_info.space = 'full Euclidean matrix space';
reference_info.rank_constrained = false;
reference_info.solver = 'Direct orthonormal DST-I via FFT';
reference_info.wall_time = wall_time;
reference_info.acceptance_tol = acceptance_tol;
reference_info.scaled_lyap_residual = scaled_residual;
reference_info.physical_lyap_residual = scaled_residual/h^2;
reference_info.boundary_norm = boundary_norm;
reference_info.cost_path = which( 'cost_LYAP_f' );
reference_info.egrad_path = which( 'egrad_LYAP_f' );
reference_info.precompute_path = which( 'precomputeAhGammahL' );
info_arc = [ ];  % Compatibility variable: no ARC iterations were executed.
if ~exist( reference_directory, 'dir' )
    mkdir( reference_directory );
end
save( file_path, 'X_ref_full', 'F_ref_full', 'norm_X_ref_full', ...
    'gradnorm_ref_full', 'reference_info', 'info_arc' );
reference.file_path = file_path;
reference.cost = F_ref_full;
reference.gradnorm = gradnorm_ref_full;
reference.ready = true;
fprintf( 'Saved full-space reference:\n  %s\n', file_path );

end

function restoreDirectSession( old_path, old_dir )

path( old_path );
cd( old_dir );

end
