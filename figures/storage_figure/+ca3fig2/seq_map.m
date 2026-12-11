function map = seq_map(n)
%SEQ_MAP Single-hue sequential colormap (light blue to dark blue).
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
if nargin < 1, n = 256; end
a = [0.86 0.92 0.98; 0.61 0.75 0.93; 0.33 0.56 0.86; 0.16 0.42 0.78; 0.09 0.27 0.56; 0.04 0.14 0.33];
x = linspace(0,1,size(a,1));
xi = linspace(0,1,n);
map = [interp1(x,a(:,1),xi)' interp1(x,a(:,2),xi)' interp1(x,a(:,3),xi)'];
end
