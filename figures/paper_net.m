function [label, color, style, k] = paper_net(key)
%PAPER_NET Label, colour and line style of a network, looked up by its scale key.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
P = paper_style();
if isnumeric(key), key = sprintf('%g', key); end
k0 = lower(strtrim(key));
switch k0
    case {'0.0001', '1e-4', '1e-04', 's0001'},                k = 1;
    case {'0.001', '1e-3', '1e-03', 's001'},                  k = 2;
    case {'0.01', '1e-2', '1e-02', 's01'},                    k = 3;
    case {'large scale', 'large-scale', 'full', 'full scale', 'full-scale'}, k = 4;
    otherwise
        k = 0;
end
if k == 0
    label = key; color = [0.4 0.4 0.4]; style = '-';
    return;
end
label = P.labels{k}; color = P.colors(k, :); style = P.styles{k};
end
