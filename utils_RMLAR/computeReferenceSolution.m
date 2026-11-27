function [ X_ref_rankK, F_ref_rankK, X_ref_rankK_mat, norm_X_ref_rankK, info_arc ] = ...
    computeReferenceSolution( problem_rankK, X0_rankK, options_arc )

% function [ X_ref_rankK, F_ref_rankK, X_ref_rankK_mat, norm_X_ref_rankK, info_arc ] = ...
%     computeReferenceSolution( problem_rankK, X0_rankK, options_arc )
% Purpose: Computes and validates a fixed-rank reference solution with ARC on
%          the free matrix interior and homogeneous Dirichlet boundaries.
% Created:     2026.09.12
% Last change: 2026.10.24

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble and function signature formatting.
%       Previous last-change date recorded in this file: 2026.09.16.

% For LYAP and NPDE physical problems. ARC operates only
% on interior rows/columns; all physical evaluations use zero-padded factors.
% This also confines random Lanczos directions to the admissible space.

k = size( X0_rankK.S, 1 );
m = size( X0_rankK.U, 1 );
n = size( X0_rankK.V, 1 );
assert( min( m-2, n-2 ) >= k, 'Reference:Dimensions', ...
    'Interior dimensions must accommodate rank K.' );
assert( isfield( problem_rankK.M, 'retr_type' ), 'Reference:Retraction', ...
    'The physical manifold must expose retr_type.' );

% QR + small SVD preserves the interior matrix, unlike merely zeroing rows
% of U and V and then treating those factors as orthonormal.
[ Qu, Ru ] = qr( X0_rankK.U( 2:end-1, : ), 0 );
[ Qv, Rv ] = qr( X0_rankK.V( 2:end-1, : ), 0 );
[ Us, S, Vs ] = svd( Ru*X0_rankK.S*Rv', 'econ' );
assert( rank( S ) == k, 'Reference:RankLoss', ...
    'Removing the boundary reduced the rank; provide a rank-K interior start.' );
Y0 = struct( 'U', Qu*Us, 'S', S, 'V', Qv*Vs );

interior.M = fixedrankembeddedfactory_modified( m-2, n-2, k, problem_rankK.M.retr_type );
interior.cost = @( Y ) problem_rankK.cost( liftPoint( Y ) );
interior.egrad = @( Y ) restrictAmbient( problem_rankK.egrad( liftPoint( Y ) ) );
interior.ehess = @( Y, H ) restrictAmbient( ...
    problem_rankK.ehess( liftPoint( Y ), liftTangent( H ) ) );

[ Y, ~, info_arc, ~ ] = arc_modified( interior, Y0, options_arc );
X_ref_rankK = liftPoint( Y );
F_ref_rankK = problem_rankK.cost( X_ref_rankK );
X_ref_rankK_mat = X_ref_rankK.U*X_ref_rankK.S*X_ref_rankK.V';
norm_X_ref_rankK = norm( X_ref_rankK_mat, 'fro' );
% A reference is usable only if it is feasible AND stationary.
g = interior.M.egrad2rgrad( Y, interior.egrad( Y ) );
gn = interior.M.norm( Y, g );
assert( isfinite( F_ref_rankK ) && isfinite( gn ), 'Reference:Nonfinite', ...
    'Reference computation produced nonfinite diagnostics.' );
% maxiter=0 is reserved for projecting/auditing a previously saved point.
if ( ~isfield( options_arc, 'maxiter' ) || options_arc.maxiter ~= 0 ) && gn > 1e-12
    error( 'Reference:NotConverged', ...
        'Dirichlet reference gradient %.8e exceeds 1e-12; reference not accepted.', gn );
end
end

function [ X ] = liftPoint( Y )
X.U = [ zeros( 1, size( Y.U, 2 ) ); Y.U; zeros( 1, size( Y.U, 2 ) ) ];
X.S = Y.S;
X.V = [ zeros( 1, size( Y.V, 2 ) ); Y.V; zeros( 1, size( Y.V, 2 ) ) ];
end

function [ H ] = liftTangent( T )
H.Up = [ zeros( 1, size( T.Up, 2 ) ); T.Up; zeros( 1, size( T.Up, 2 ) ) ];
H.M = T.M;
H.Vp = [ zeros( 1, size( T.Vp, 2 ) ); T.Vp; zeros( 1, size( T.Vp, 2 ) ) ];
end

function [ A ] = restrictAmbient( A )
if isstruct( A )
    A.U = A.U( 2:end-1, : );
    A.V = A.V( 2:end-1, : );
else
    A = A( 2:end-1, 2:end-1 );
end
end
