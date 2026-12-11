function panel_weights(fig,W,T,S,L)
%PANEL_WEIGHTS Figure 2D: PC-to-PC weight matrices during training and their means.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
cmName = 'blue';
if isfield(S,'weightColormap') && ~isempty(S.weightColormap), cmName = S.weightColormap; end
if strcmpi(cmName,'viridis'), map = ca3fig2.viridis_map(256);
elseif strcmpi(cmName,'jet'), map = jet(256);
else, map = ca3fig2.seq_map(256); end

vals = [];
for k = 1:numel(W.matrices)
    M = W.matrices{k};
    if ~isempty(M), vals = [vals; M(isfinite(M))]; end %#ok<AGROW>
end
if isempty(vals), cl = [0 1]; else, cl = [min(0,min(vals)) max(vals)]; end
if cl(1)==cl(2), cl(2) = cl(1) + 1; end

o = W.order + 1;
n = numel(o);
[tk,tl] = group_ticks(W,n);      % ticks at assembly centres: 1, 2, 3, bg

lastAx = [];
for j = 1:4
    pos = [L.maps(1)+(j-1)*(L.maps(3)+L.gap) L.maps(2) L.maps(3) L.maps(4)];
    ax = axes('Parent',fig,'Position',pos);
    if j>numel(W.presentations) || isempty(W.matrices{j})
        axis(ax,'off');
        text(ax,0.5,0.5,{'Snapshot','not saved'},'HorizontalAlignment','center','Units','normalized', ...
            'Color',[0.45 0.45 0.45]);
    else
        nanc = [1 1 1];
        if isfield(S,'weightNaNColor') && numel(S.weightNaNColor)==3, nanc = S.weightNaNColor; end
        image(ax,to_rgb(W.matrices{j}(o,o),map,cl,nanc));
        set(ax,'YDir','reverse','XLim',[0.5 n+0.5],'YLim',[0.5 n+0.5], ...
            'XTick',tk,'XTickLabel',tl,'YTick',tk,'YTickLabel',tl, ...
            'FontSize',S.fontSize-1,'Box','off','TickLength',[0 0],'XColor','none','YColor','none');
        axis(ax,'image');
        colormap(ax,map); caxis(ax,cl);
        if j==1   % axis label as text: with the axis lines hidden, ylabel would sit on the group labels
            text(ax,0.5-0.27*n,n/2,'Postsynaptic PC','Rotation',90,'HorizontalAlignment','center', ...
                 'VerticalAlignment','middle','FontSize',S.fontSize,'Color',[0.15 0.15 0.15],'Clipping','off');
        end
        tl_draw(ax,tk,tl,n,j==1,S);   % group labels as text (the axis lines are hidden)
        lastAx = ax;
    end
    if j<=numel(W.presentations)
        title(ax,sprintf('%d presentations',W.presentations(j)),'FontWeight','bold','FontSize',S.fontSize);
    end
end
xlab = 'Presynaptic PC';   % bars: assemblies 1 to 3; bg: outside assemblies (caption)
p1 = L.maps; p4 = [L.maps(1)+3*(L.maps(3)+L.gap) L.maps(2) L.maps(3) L.maps(4)];
lx = axes('Parent',fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1],'HitTest','off');
yLab = p1(2) - 0.056*(17/S.figureSizeCm(2))*(S.fontSize/7);   % below the tick labels (room for the printed 8-pt ticks)
text(lx,(p1(1)+p4(1)+p4(3))/2,yLab,xlab,'HorizontalAlignment','center', ...
    'VerticalAlignment','middle','FontName',S.fontName,'FontSize',S.fontSize);

if ~isempty(lastAx)
    p = get(lastAx,'Position');
    cb = axes('Parent',fig,'Position',[p(1)+p(3)+0.010 p(2) 0.008 p(4)]);
    image(cb,[0 1],cl,reshape(map,[256 1 3]));
    set(cb,'YDir','normal','XTick',[],'YAxisLocation','right','FontSize',S.fontSize-1, ...
        'TickDir','out','Box','on','XLim',[0 1],'YLim',cl,'Layer','top');
    ylabel(cb,'Weight','FontSize',S.fontSize-1);
end

if isfield(L,'evo') && isfield(W,'evolution')
    E = W.evolution;
    ax = axes('Parent',fig,'Position',L.evo); hold(ax,'on');
    if isempty(E.presentations) || ~W.hasAssemblies
        text(ax,0.5,0.5,{'No weight','snapshots'},'Units','normalized','HorizontalAlignment','center', ...
            'Color',[0.45 0.45 0.45],'FontSize',S.fontSize-1);
        set(ax,'XTick',[],'YTick',[]);
    else
        cIn = map(round(0.80*size(map,1)),:); cOut = [0.45 0.45 0.45];
        x = E.presentations;
        for k = 1:numel(x)      % +/- 1 SD across synapses
            plot(ax,[x(k) x(k)],E.withinMean(k)+E.withinSD(k)*[-1 1],'-','Color',cIn,'LineWidth',0.6);
            plot(ax,[x(k) x(k)],E.otherMean(k)+E.otherSD(k)*[-1 1],'-','Color',cOut,'LineWidth',0.6);
        end
        plot(ax,x,E.withinMean,'-o','Color',cIn,'MarkerFaceColor',cIn,'MarkerSize',3.5,'LineWidth',1.1);
        plot(ax,x,E.otherMean,'-s','Color',cOut,'MarkerFaceColor',cOut,'MarkerSize',3.5,'LineWidth',1.1);
        yl = [0 max(1,1.12*max([E.withinMean+E.withinSD, E.otherMean+E.otherSD]))];
        xl = [min(x)-0.04*max(1,max(x)-min(x)), max(x)+0.04*max(1,max(x)-min(x))];
        if xl(1)==xl(2), xl = xl + [-1 1]; end
        set(ax,'XLim',xl,'YLim',yl,'XTick',x,'FontSize',S.fontSize-1,'Box','off','TickDir','out');
        text(ax,0.05,0.97,'assemblies','Units','normalized','Color',cIn,'FontSize',S.fontSize-1.5, ...
            'VerticalAlignment','top');
        text(ax,0.05,0.85,'other','Units','normalized','Color',cOut,'FontSize',S.fontSize-1.5, ...
            'VerticalAlignment','top');
        xlabel(ax,'Training presentations'); ylabel(ax,'Weight (mean \pm SD)');
    end
    hold(ax,'off');
end
end

function rgb = to_rgb(M,map,cl,nanc)
idx = round((M - cl(1))/(cl(2)-cl(1))*(size(map,1)-1)) + 1;
idx = min(max(idx,1),size(map,1));
rgb = zeros([size(M) 3]);
ok = isfinite(M);
for c = 1:3
    ch = nanc(c)*ones(size(M)); col = map(:,c);
    ch(ok) = col(idx(ok));
    rgb(:,:,c) = ch;
end
end

function [tk,tl] = group_ticks(W,n)
tk = []; tl = {};
for b = 1:size(W.assemblyBounds,1)
    tk(end+1) = mean(W.assemblyBounds(b,:)); tl{end+1} = sprintf('%d',b); %#ok<AGROW>
end
if W.nBackgroundShown > 0
    if isempty(W.assemblyBounds), first = 1; else, first = W.assemblyBounds(end,2) + 1; end
    tk(end+1) = (first + n)/2; tl{end+1} = 'bg';
end
if isempty(tk), tk = [1 n]; tl = {'1',sprintf('%d',n)}; end
end

function tl_draw(ax,tk,tl,n,left,S)
set(ax,'XTickLabel',{},'YTickLabel',{});
for i = 1:numel(tk)
    text(ax,tk(i),n+0.5+0.04*n,tl{i},'HorizontalAlignment','center','VerticalAlignment','top', ...
         'FontSize',S.fontSize-1,'Color',[0.15 0.15 0.15],'Clipping','off');
    if left
        text(ax,0.5-0.04*n,tk(i),tl{i},'HorizontalAlignment','right','VerticalAlignment','middle', ...
             'FontSize',S.fontSize-1,'Color',[0.15 0.15 0.15],'Clipping','off');
    end
end
end
