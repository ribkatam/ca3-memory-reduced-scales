function panel_before_after(fig,R,S,C,pos)
%PANEL_BEFORE_AFTER Reconstruction of the stored pattern before and after training.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
P = R.paired;
gap = 0.12*pos(3);
w = (pos(3) - gap)/2;
spec = {{P.pre,P.post,'Output, all PCs',P.cue}, ...
        {P.preExcl,P.postExcl,'Non-cued PCs only',[]}};
preCol = [0.55 0.55 0.55]; postCol = C.uncued;
allv = [P.pre P.post P.preExcl P.postExcl P.cue];
allv = allv(isfinite(allv));
if isempty(allv), yl = [0 1]; else, yl = [min(-0.1,min(allv)-0.05) min(1,max(allv)+0.08)]; end
for j = 1:2
    ax = axes('Parent',fig,'Position',[pos(1)+(j-1)*(w+gap) pos(2) w pos(4)]); hold(ax,'on');
    a = spec{j}{1}; b = spec{j}{2};
    plot(ax,[0.5 2.5],[0 0],'-','Color',[0.8 0.8 0.8],'LineWidth',0.5);
    if ~isempty(spec{j}{4})
        cv = median(spec{j}{4}(isfinite(spec{j}{4})));
        plot(ax,[0.5 2.5],[cv cv],'--','Color',C.cued,'LineWidth',0.7);
        text(ax,0.55,cv,'cue alone','Color',C.cued,'FontSize',S.fontSize-1.5,'VerticalAlignment','bottom');
    end
    n = numel(b);
    jit = 0.06*((1:n) - (n+1)/2)/max(1,n/2);
    for k = 1:n
        if isfinite(a(k)) && isfinite(b(k))
            plot(ax,[1 2]+jit(k),[a(k) b(k)],'-','Color',[0.75 0.75 0.75],'LineWidth',0.6);
        end
    end
    ok = isfinite(a);
    plot(ax,1+jit(ok),a(ok),'o','MarkerSize',4,'MarkerFaceColor',preCol,'MarkerEdgeColor','none');
    ok = isfinite(b);
    plot(ax,2+jit(ok),b(ok),'o','MarkerSize',4,'MarkerFaceColor',postCol,'MarkerEdgeColor','none');
    if any(isfinite(a)), plot(ax,1+[-0.18 0.18],median(a(isfinite(a)))*[1 1],'-k','LineWidth',1.4); end
    if any(isfinite(b)), plot(ax,2+[-0.18 0.18],median(b(isfinite(b)))*[1 1],'-k','LineWidth',1.4); end
    if ~any(isfinite(a))
        text(ax,1,mean(yl),{'Not','recorded'},'HorizontalAlignment','center','FontSize',S.fontSize-1.5, ...
            'Color',[0.45 0.45 0.45]);
    end
    hold(ax,'off');
    set(ax,'XLim',[0.5 2.5],'XTick',[1 2],'XTickLabel',{'Before','After'},'YLim',yl, ...
        'FontSize',S.fontSize,'Box','off');
    xlabel(ax,'Training');
    if j==1, ylabel(ax,'PCC with stored pattern'); end
    title(ax,spec{j}{3},'FontWeight','normal','FontSize',S.fontSize);
    d = b - a; d = d(isfinite(d));
    if isempty(d)
        st = sprintf('n = %d presentations',sum(isfinite(b)));
    else
        if numel(d)==1, pw = 'pair'; else, pw = 'pairs'; end
        st = sprintf('median change %+.2f, n = %d %s',median(d),numel(d),pw);
        if numel(d) >= 6, st = sprintf('%s, p = %.3g',st,signflip_p(d)); end
    end
    text(ax,0.5,-0.30,st,'Units','normalized','HorizontalAlignment','center', ...
        'FontSize',S.fontSize-1.5,'Color',[0.3 0.3 0.3]);
end
end

function p = signflip_p(d)
n = numel(d);
if n > 16, p = NaN; return; end
s = dec2bin(0:2^n-1) == '1';
m = mean((1-2*s).*repmat(d(:)',2^n,1),2);
p = mean(abs(m) >= abs(mean(d)) - 1e-12);
end
