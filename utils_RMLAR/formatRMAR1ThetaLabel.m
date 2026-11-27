function [ label ] = formatRMAR1ThetaLabel( value )

% function [ label ] = formatRMAR1ThetaLabel( value )
% Purpose: Formats a positive coarse stopping factor for a LaTeX legend.

if value >= 1e-2
    label = sprintf( '%g', value );
    return
end
parts = strsplit( sprintf( '%.5e', value ), 'e' );
coefficient = str2double( parts{1} );
exponent = str2double( parts{2} );
if coefficient==1
    label = sprintf( '10^{%d}', exponent );
else
    label = sprintf( '%g\\times 10^{%d}', coefficient, exponent );
end
end
