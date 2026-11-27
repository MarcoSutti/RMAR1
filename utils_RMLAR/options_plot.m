% Script: options_plot.m
% Purpose: Sets the shared LaTeX interpreters, axes font size and colour
%          definitions used by the project plotting scripts.
% Created:     2022.08.30
% Last change: 2026.10.26

%   Oct 26, 2026:
%       Added Lime, Mauve and Periwinkle; sorted colours alphabetically.
%       Added Arctic, Orange and Red; retained existing lowercase colours.

%   Oct 24, 2026:
%       Applied consistent MATLAB spacing and statement layout.

%   Oct 21, 2026:
%       Standardised the preamble in the RMLAR documentation style.
%       Previous last-change date recorded in this file: 2026.10.01.

% Plot options.
%--------------------------------------------------------------------------
% Set LaTeX interpreters and the default axes font size.

set( 0, 'defaultAxesTickLabelInterpreter', 'latex' );
set( 0, 'defaultLegendInterpreter', 'latex' );
set( 0, 'defaultTextInterpreter', 'latex' );
set( 0, 'defaultAxesFontSize', 20 );   % Font size in points.
%--------------------------------------------------------------------------
% Shared plot colors.
Arctic = [ 0.510, 0.933, 0.992 ];
blue = [ 0.239, 0.376, 0.655 ];
Candy = [ 0.824, 0.078, 0.016 ];
Cerulean = [ 0.016, 0.573, 0.761 ];
Cherry = [ 0.600, 0.059, 0.008 ];
Cobalt = [ 0.075, 0.220, 0.745 ];
Crimson = [ 0.725, 0.055, 0.039 ];
darkgray = [ 0.2549, 0.2549, 0.2549 ];
Emerald = [ 0.008, 0.541, 0.059 ];
gray1 = [ 0.808, 0.808, 0.808 ];
gray2 = [ 0.553, 0.557, 0.557 ];
gray3 = [ 0.255, 0.255, 0.255 ];
green = [ 0.667, 0.706, 0.118 ];
Lime = [ 0.682, 0.953, 0.349 ];
Mauve = [ 0.478, 0.286, 0.533 ];
Merigold = [ 0.988, 0.682, 0.118 ];
Moss = [ 0.275, 0.427, 0.114 ];
Olive = [ 0.596, 0.749, 0.392 ];
Orange = [ 0.929, 0.439, 0.078 ];
orange = [ 0.870, 0.443, 0.137 ];
Orchid = [ 0.686, 0.412, 0.937 ];
Parakeet = [ 0.012, 0.753, 0.290 ];
Periwinkle = [ 0.745, 0.576, 0.831 ];
Purple = [ 0.639, 0.173, 0.769 ];
Red = [ 0.816, 0.192, 0.176 ];
red = [ 0.827, 0.341, 0.306 ];
Rose = [ 0.890, 0.141, 0.169 ];
Sand = [ 0.847, 0.7215, 0.3882 ];
Scarlet = [ 0.565, 0.051, 0.035 ];
Sky = [ 0.388, 0.773, 0.855 ];
Slate = [ 0.459, 0.486, 0.533 ];
Stone = [ 0.349, 0.471, 0.557 ];
Teal = [ 0.282, 0.667, 0.678 ];
yellow = [ 0.894, 0.671, 0.094 ];
