function out = compose_figure(parts, out, widthIn)
%COMPOSE_FIGURE Stack figure parts into one figure and export it once.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
if nargin < 3 || isempty(widthIn), widthIn = 10.7; end
H = sum([parts.heightIn]);
isOctave = exist('OCTAVE_VERSION','builtin') ~= 0;
testPanels = isOctave && ~isempty(getenv('CA3_UIPANEL_TEST'));   % test hook: draw into uipanels, no export
if ~isOctave || testPanels
    fig = figure('Color','w','Units','inches','Position',[0.3 0.3 widthIn H], ...
                 'PaperUnits','inches','PaperSize',[widthIn H],'PaperPositionMode','manual', ...
                 'PaperPosition',[0 0 widthIn H],'InvertHardcopy','off');
    try, set(fig,'WindowStyle','normal'); set(fig,'Units','inches','Position',[0.3 0.3 widthIn H]); catch, end
    y = H;
    panels = gobjects(1, numel(parts));
    for k = 1:numel(parts)
        y = y - parts(k).heightIn;
        p = uipanel('Parent',fig,'Units','normalized','Position',[0 y/H 1 parts(k).heightIn/H], ...
                    'BorderType','none','BackgroundColor','w');
        panels(k) = p;
        parts(k).draw(p);
    end
    drawnow;
    if testPanels, fprintf('uipanel path drew %d parts without errors\n', numel(parts)); return; end
    flatten_panels(fig, panels, parts, H);   % print() refuses figures that hold uipanels
    paper_finalize(fig);                     % 18 cm wide, printed type sizes (paper_style)
    print(fig,[out '.png'],'-dpng','-r300');
    try, print(fig,[out '.pdf'],'-dpdf','-painters'); catch, print(fig,[out '.pdf'],'-dpdf'); end
    try, print(fig,[out '.svg'],'-dsvg','-painters'); catch, print(fig,[out '.svg'],'-dsvg'); end
    fprintf('Wrote %s.png / .pdf / .svg (%.1f x %.1f in)\n', out, widthIn, H);
else
    imgs = cell(1,numel(parts));
    for k = 1:numel(parts)
        f = figure('Color','w','Units','inches','Position',[0.3 0.3 widthIn parts(k).heightIn], ...
                   'PaperUnits','inches','PaperSize',[widthIn parts(k).heightIn], ...
                   'PaperPosition',[0 0 widthIn parts(k).heightIn],'InvertHardcopy','off');
        parts(k).draw(f);
        paper_finalize(f);
        tmp = [tempname() '.png'];
        print(f,tmp,'-dpng','-r150');
        imgs{k} = imread(tmp); delete(tmp); close(f);
    end
    w = min(cellfun(@(x) size(x,2), imgs));
    imgs = cellfun(@(x) x(:,1:w,:), imgs, 'UniformOutput', false);
    imwrite(vertcat(imgs{:}), [out '.png']);
    fprintf('Wrote %s.png (Octave: PNG only, parts stacked)\n', out);
end
end

function flatten_panels(fig, panels, parts, H)
y = H;
for k = 1:numel(parts)
    y = y - parts(k).heightIn;
    p = panels(k);
    if ~isgraphics(p), continue; end
    ch = allchild(p);
    t = get(ch, 'Type'); if ischar(t), t = {t}; end
    keep = ch(ismember(t, {'axes', 'legend', 'colorbar', 'polaraxes'}));
    isPane = strcmp(t, 'annotationpane');            % MATLAB's own annotation layer
    emptyPane = isPane & arrayfun(@(h) isempty(allchild(h)), ch);
    skipped = setdiff(unique(t(~emptyPane)), {'axes', 'legend', 'colorbar', 'polaraxes'});
    if ~isempty(skipped)
        warning('CA3:Flatten', 'Part %d: not copied (%s).', k, strjoin(skipped, ', '));
    end
    if isempty(keep), delete(p); continue; end
    manual = true(size(keep));
    for i = 1:numel(keep)
        if any(strcmp(get(keep(i), 'Type'), {'legend', 'colorbar'}))
            manual(i) = any(strcmpi(get(keep(i), 'Location'), {'none', 'manual'}));
        end
        if manual(i), set(keep(i), 'Units', 'normalized'); end
    end
    pos = get(keep(manual), 'Position'); if ~iscell(pos), pos = {pos}; end
    new = copyobj(keep, fig);
    newManual = new(manual);
    for i = 1:numel(newManual)
        q = pos{i};
        set(newManual(i), 'Units', 'normalized', ...
            'Position', [q(1), y / H + q(2) * parts(k).heightIn / H, q(3), q(4) * parts(k).heightIn / H]);
    end
    delete(p);
end
drawnow;
end
