function P = paper_style()
%PAPER_STYLE One place for the look of every paper figure (Frontiers rules).
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
P.widthIn  = 17.7 / 2.54;
P.font     = 'Times New Roman';
P.fs       = 8;      % every tick label, axis label, legend and number
P.fsTitle  = 9;      % panel titles
P.fsLetter = 11;     % panel letters
P.minLine  = 0.5;    % thinnest line (pt)

P.keys   = {'0.0001', '0.001', '0.01', 'Large scale'};
P.labels = {'s = 10^{-4}', 's = 10^{-3}', 's = 10^{-2}', 'Large-scale'};   % TeX
P.plain  = {'s = 1e-4', 's = 1e-3', 's = 1e-2', 'Large-scale'};            % for Interpreter none
P.colors = [230 159 0; 86 180 233; 204 121 167; 0 0 0] / 255;
P.styles = {'-', '--', ':', '-'};
P.mfa    = 'MFA ORDEN';   % one name for the cell type everywhere
end
