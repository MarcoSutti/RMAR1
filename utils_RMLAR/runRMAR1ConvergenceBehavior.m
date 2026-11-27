function [ output_file, singular_values_dual_axis_output_file ] = runRMAR1ConvergenceBehavior( overrides )

% function [ output_file, singular_values_dual_axis_output_file ] = runRMAR1ConvergenceBehavior( overrides )
% Purpose: Runs the editable convergence script in an isolated workspace
%          for automated manuscript reproduction and plot refreshes.
% Created:     2026.10.30
% Last change: 2026.10.30
%
% Open Driver_RMAR1_ConvergenceBehavior.m and press Run for interactive use.
% Batch overrides replace only the supplied configuration fields.

if nargin < 1
    overrides = struct( );
end
assert( isstruct( overrides ) && isscalar( overrides ), ...
    'ConvergenceBehavior:Overrides', 'Supply a scalar configuration structure.' );
convergence_behavior_overrides = overrides;
script_file = fullfile( fileparts( fileparts( mfilename( 'fullpath' ) ) ), ...
    'Driver_RMAR1_ConvergenceBehavior.m' );
run( script_file );
end
