function panel_mechanism(fig,T,R,X,S,C,posD1,posD2)
%PANEL_MECHANISM Mechanism panels of the storage figure.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

ax = axes('Parent',fig,'Position',posD1);
M = R.spec; [nP,nQ] = size(M);
map = ca3fig2.seq_map(256);
map = [linspace(1,map(1,1),40)' linspace(1,map(1,2),40)' linspace(1,map(1,3),40)'; map];   % white at 0
idx = round(min(max(M,0),1)*(size(map,1)-1)) + 1;
rgb = ones(nP,nQ,3);
for c = 1:3
    ch = 0.94*ones(nP,nQ); col = map(:,c); ok = isfinite(M); ch(ok) = col(idx(ok)); rgb(:,:,c) = ch;
end
image(ax,rgb); hold(ax,'on');
for p = 1:nP
    for q = 1:nQ
        if ~isfinite(M(p,q))
            text(ax,q,p,'n/a','HorizontalAlignment','center','VerticalAlignment','middle', ...
                'FontSize',S.fontSize-1,'Color',[0.45 0.45 0.45]);
            continue;
        end
        tc = [0 0 0]; if M(p,q) > 0.55, tc = [1 1 1]; end
        text(ax,q,p,sprintf('%.2f',M(p,q)),'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'FontSize',S.fontSize-0.5,'Color',tc);
    end
end
for p = 1:min(nP,nQ)      % outline the cued assembly
    plot(ax,p+[-0.5 0.5 0.5 -0.5 -0.5],p+[-0.5 -0.5 0.5 0.5 -0.5],'-','Color',[0 0 0],'LineWidth',1.2);
end
hold(ax,'off');
set(ax,'XTick',1:nQ,'YTick',1:nP,'XLim',[0.5 nQ+0.5],'YLim',[0.5 nP+0.5],'YDir','reverse', ...
    'XTickLabel',[arrayfun(@(q) sprintf('A%d',q),1:nP,'UniformOutput',false) {'Other PCs'}], ...
    'YTickLabel',arrayfun(@(p) sprintf('Cue A%d',p),1:nP,'UniformOutput',false), ...
    'FontSize',S.fontSize,'TickLength',[0 0],'Box','on');
xlabel(ax,'PCs of assembly (cued assembly: uncued cells)');
ylabel(ax,'Partial cue to');
colormap(ax,map); caxis(ax,[0 1]);
p = get(ax,'Position'); cb = colorbar(ax); set(ax,'Position',p);
set(cb,'Position',[p(1)+p(3)+0.012 p(2) 0.009 p(4)],'FontSize',S.fontSize-1,'TickDirection','out');
ylabel(cb,'Fraction firing in the response window','FontSize',S.fontSize-1);
nUq = unique(R.specN(:))';
nRunTxt = '';
if isfield(R,'nSeedRuns') && R.nSeedRuns > 1, nRunTxt = sprintf(' from %d runs',R.nSeedRuns); end
if numel(nUq)==1, nTxt = sprintf('%d',nUq); else, nTxt = sprintf('%d to %d',min(nUq),max(nUq)); end
if isequal(nUq,1), tw = 'trial'; else, tw = 'trials'; end
text(ax,0,1.03,sprintf('mean of %s %s per row%s; response window %g to %g ms', ...
    nTxt,tw,nRunTxt,R.retrievalWindowMs),'Units','normalized', ...
    'FontSize',S.fontSize-1.5,'Color',[0.35 0.35 0.35],'VerticalAlignment','bottom');

mode = 'training';
if isfield(S,'panelD2') && ~isempty(S.panelD2), mode = lower(S.panelD2); end
if strcmp(mode,'training')
    ca3fig2.panel_training(fig,R,S,C,posD2);
    return;
elseif ~strcmp(mode,'latency')
    ca3fig2.panel_before_after(fig,R,S,C,posD2);
    return;
end
ax = axes('Parent',fig,'Position',posD2); hold(ax,'on');
lw = S.latencyWindowMs;
if ~X.ok
    text(ax,0.5,0.5,'No weight snapshot available','Units','normalized','HorizontalAlignment','center');
    hold(ax,'off'); return;
end
gcol = {C.uncued, [0.90 0.55 0.10], [0.62 0.62 0.62]};
gsz  = [5 4 3];
glab = {'Uncued, same assembly','Other stored assemblies','Outside assemblies'};
noY = lw(2) + 0.12*diff(lw);                        % band for PCs that did not spike
h = zeros(1,3);
for g = [3 2 1]                                      % draw the target group last (on top)
    s = X.group==g;
    if ~any(s), h(g) = plot(ax,NaN,NaN,'o','MarkerFaceColor',gcol{g},'MarkerEdgeColor','none'); continue; end
    y = X.latency(s); x = X.input(s);
    miss = ~isfinite(y);
    jit = 0.035*diff(lw)*(mod((1:sum(miss))',7)-3)/3;
    y(miss) = noY + jit;
    h(g) = plot(ax,x,y,'o','MarkerSize',gsz(g),'MarkerFaceColor',gcol{g},'MarkerEdgeColor','none');
end
plot(ax,get(ax,'XLim'),[lw(2) lw(2)],':','Color',[0.5 0.5 0.5],'LineWidth',0.5);
yl = [lw(1) noY + 0.08*diff(lw)];
yt = lw(1):20:lw(2);
set(ax,'YLim',yl,'YTick',[yt noY],'YTickLabel',[arrayfun(@(v) sprintf('%g',v),yt,'UniformOutput',false) {'none'}], ...
    'YDir','normal','FontSize',S.fontSize,'Box','off');
xlabel(ax,sprintf('Summed weight from cued PCs (presentation %d)',X.presentation));
ylabel(ax,'First-spike latency after cue (ms)');
lg = legend(ax,h,glab,'Box','off','FontSize',S.fontSize-1);
set(lg,'Location','none'); p = get(ax,'Position');
try, set(lg,'Units','normalized','Position',[p(1)+p(3)+0.005 p(2)+p(4)-0.09 0.11 0.08]); catch, end
s = sprintf(['Spiked within %g to %g ms:\n  same assembly %.0f%%\n  other assemblies %.0f%%\n' ...
    '  outside %.0f%%\nPre-cue window: %.0f%%, %.0f%%, %.0f%%'], lw, 100*X.respFrac, 100*X.respFracPre);
text(ax,1.02,0.42,s,'Units','normalized','FontSize',S.fontSize-1.5,'Color',[0.25 0.25 0.25], ...
    'VerticalAlignment','top','Interpreter','none');
hold(ax,'off');
end

function map = diverging(n)
a = [0.13 0.40 0.67; 0.57 0.77 0.87; 1 1 1; 0.96 0.65 0.51; 0.70 0.09 0.17];
x = linspace(0,1,size(a,1)); xi = linspace(0,1,n);
map = [interp1(x,a(:,1),xi)' interp1(x,a(:,2),xi)' interp1(x,a(:,3),xi)'];
end
