function panel_training(fig,R,S,C,pos)
%PANEL_TRAINING Reconstruction against the number of training presentations.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
Tn = R.training;
gap = 0.14*pos(3);
w = (pos(3) - gap)/2;
x = Tn.presentations;
dotCol = 0.55*[1 1 1] + 0.45*C.uncued;
for j = 1:2
    ax = axes('Parent',fig,'Position',[pos(1)+(j-1)*(w+gap) pos(2) w pos(4)]); hold(ax,'on');
    if isempty(x)
        text(ax,0.5,0.5,{'Training presentations','not in the config'},'Units','normalized', ...
            'HorizontalAlignment','center','Color',[0.45 0.45 0.45],'FontSize',S.fontSize-1);
        set(ax,'XTick',[],'YTick',[]); hold(ax,'off'); continue;
    end
    if numel(x) > 1, span = max(x) - min(x); else, span = max(1,x); end
    jw = 0.012*span;
    if j==1, series = {Tn.recon}; cols = {C.uncued}; mks = {'o'}; names = {'Reconstruction'};
    else, series = {Tn.recall, Tn.offTarget}; cols = {C.uncued, C.nontarget}; mks = {'o','s'};
        names = {'Uncued cells recalled','Off-target PCs active'}; end
    lo = 0;
    for s = 1:numel(series)
        m = nan(size(x));
        for k = 1:numel(x)
            v = series{s}{k}; v = v(isfinite(v));
            if isempty(v), continue; end
            n = numel(v);
            jit = jw*((1:n) - (n+1)/2)/max(1,n/2);
            if s==1, dc = dotCol; else, dc = 0.6*[1 1 1] + 0.4*cols{s}; end
            plot(ax,x(k)+jit,v,'.','Color',dc,'MarkerSize',6);
            m(k) = mean(v); lo = min(lo,min(v));
        end
        ok = isfinite(m);
        plot(ax,x(ok),m(ok),['-' mks{s}],'Color',cols{s},'MarkerFaceColor',cols{s},'MarkerSize',3.8,'LineWidth',1.2);
        if numel(series) > 1      % key at mid-height on the right, clear of a rising curve
            text(ax,0.97,0.50-0.10*(s-1),names{s},'Units','normalized','Color',cols{s}, ...
                'FontSize',S.fontSize-1.5,'VerticalAlignment','top','HorizontalAlignment','right');
        end
    end
    plot(ax,[min(x)-0.06*span max(x)+0.06*span],[0 0],'-','Color',[0.8 0.8 0.8],'LineWidth',0.5);
    if j==1
        text(ax,max(x)+0.05*span,2,'cue alone','Color',[0.5 0.5 0.5],'FontSize',S.fontSize-1.5, ...
            'HorizontalAlignment','right','VerticalAlignment','bottom');
        ylabel(ax,'Reconstruction (%)');
    else
        ylabel(ax,'Cells firing (%)');
    end
    lo = min(0,20*floor(lo/20));
    set(ax,'XLim',[min(x)-0.06*span max(x)+0.06*span],'YLim',[lo 105],'YTick',lo:20:100,'XTick',x, ...
        'FontSize',S.fontSize,'Box','off');
    xlabel(ax,'Training presentations');
    hold(ax,'off');
    if j==1
        nT = cellfun(@numel,Tn.recon);
        if numel(x)==1
            st = sprintf('n = %d presentations; one training length recorded (add S.trainingRoots)',nT);
        elseif all(nT==nT(1))
            st = sprintf('n = %d test presentations per point (seed x pattern); line: mean',nT(1));
        else
            st = sprintf('n = %d to %d test presentations per point; line: mean',min(nT),max(nT));
        end
        text(ax,0,1.04,st,'Units','normalized','FontSize',S.fontSize-1.5,'Color',[0.35 0.35 0.35], ...
            'VerticalAlignment','bottom');
    end
end
end
