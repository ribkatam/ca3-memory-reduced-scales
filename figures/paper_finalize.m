function paper_finalize(fig)
%PAPER_FINALIZE Resize a drawn figure to the printed width and set the printed type sizes.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
P = paper_style();
set(fig, 'Units', 'inches');
pos = get(fig, 'Position');
k = P.widthIn / pos(3);
if abs(k - 1) > 1e-3
    W = P.widthIn; H = pos(4) * k;
    set(fig, 'Position', [pos(1) pos(2) W H], 'PaperUnits', 'inches', 'PaperSize', [W H], ...
             'PaperPositionMode', 'manual', 'PaperPosition', [0 0 W H]);
end
h = findall(fig, '-property', 'FontSize');
for i = 1:numel(h)
    try
        f = get(h(i), 'FontSize');
        if f < 10,      g = P.fs;
        elseif f < 13,  g = P.fsTitle;
        elseif f <= 30, g = P.fsLetter;
        else,           g = f * k;
        end
        set(h(i), 'FontSize', g);
    catch
    end
end
h = findall(fig, '-property', 'LineWidth');
for i = 1:numel(h)
    try
        w = get(h(i), 'LineWidth');
        if w > 0 && w < P.minLine, set(h(i), 'LineWidth', P.minLine); end
    catch
    end
end
drawnow;
end
