function panel_quant(fig,R,S,C,posD1,posD2)
%PANEL_QUANT Recruitment time course and completion against cue fraction.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

ax = axes('Parent',fig,'Position',posD1); hold(ax,'on');
cueDur = S.stimDurationMs;
if isfield(R,'cueDurationMs') && ~isempty(R.cueDurationMs), cueDur = R.cueDurationMs; end
patch(ax,[0 cueDur cueDur 0],[0 0 1 1],C.cueShade,'EdgeColor','none','HandleVisibility','off');
names  = {'cued','uncued','nontarget','basket','mfa'};
cols   = {C.cued,C.uncued,C.nontarget,C.basket,C.mfa};
labs   = {'Cued target neurons','Uncued target neurons','Non-target pyramidal neurons', ...
          'Basket neurons','MFA-ORDEN neurons'};
styles = {'-','-','-','--','--'};
minN = 5; if isfield(S,'minTrialsForCI'), minN = S.minTrialsForCI; end
showCI = R.nTimeTrials >= minN;
for k = 1:numel(names)
    m = R.timeMean.(names{k});
    if all(~isfinite(m)), continue; end
    if showCI
        lo = R.timeLo.(names{k}); hi = R.timeHi.(names{k});
        patch(ax,[R.timeMs fliplr(R.timeMs)],[lo fliplr(hi)],cols{k}, ...
            'FaceColor',0.78*[1 1 1]+0.22*cols{k},'EdgeColor','none','HandleVisibility','off');
    elseif R.nTimeTrials > 1 && k <= 2
        D = R.timeTrials.(names{k});
        for q = 1:size(D,1)
            plot(ax,R.timeMs,D(q,:),'-','Color',0.7*[1 1 1]+0.3*cols{k},'LineWidth',0.5, ...
                'HandleVisibility','off');
        end
    end
end
hs = []; hl = {};
for k = 1:numel(names)
    m = R.timeMean.(names{k});
    if all(~isfinite(m)), continue; end
    hs(end+1) = plot(ax,R.timeMs,m,styles{k},'Color',cols{k},'LineWidth',1.2); %#ok<AGROW>
    hl{end+1} = labs{k}; %#ok<AGROW>
end
rw = R.retrievalWindowMs;
plot(ax,rw,[0.995 0.995],'-','Color',[0 0 0],'LineWidth',2.5,'HandleVisibility','off');
set(ax,'XLim',S.recruitWindowMs,'YLim',[0 1],'Layer','top','FontSize',S.fontSize);
xlabel(ax,'Time after cue onset (ms)');
ylabel(ax,'Fraction of active neurons');
text(ax,cueDur/2,0.93,{'Cue',sprintf('(%g ms)',cueDur)},'HorizontalAlignment','center', ...
    'VerticalAlignment','top','FontSize',S.fontSize-0.5);
if ~isempty(hs)
    lg = legend(ax,hs,hl,'Location','northeast','Box','off','FontSize',S.fontSize-1);
    try, set(lg,'Color','none'); catch, end
end
if showCI
    note = sprintf('mean \\pm %g%% CI, n = %d trials; %g ms window; black bar: response window', ...
        100*S.ciLevel,R.nTimeTrials,S.activityWindowMs);
else
    note = sprintf('mean (thin: single trials), n = %d; %g ms window; black bar: response window', ...
        R.nTimeTrials,S.activityWindowMs);
end
text(ax,1.0,1.02,note,'Units','normalized','FontSize',S.fontSize-1.5,'Color',[0.35 0.35 0.35], ...
    'VerticalAlignment','bottom','HorizontalAlignment','right');
hold(ax,'off');

ax = axes('Parent',fig,'Position',posD2); hold(ax,'on');
hs = []; hl = {};
mk = {'o','s'};
for c = 1:numel(R.cond)
    q = R.cond(c);
    if strncmpi(q.name,'Untrained',9), col = C.untrained; m = mk{2}; else, col = C.trained; m = mk{1}; end
    ok = q.nTrials>0 & isfinite(q.success);
    if ~any(ok), continue; end
    x = q.fracs(ok); y = q.success(ok); lo = q.ciLow(ok); hi = q.ciHigh(ok);
    for j = 1:numel(x)
        plot(ax,[x(j) x(j)],[lo(j) hi(j)],'-','Color',col,'LineWidth',1,'HandleVisibility','off');
        plot(ax,x(j)+[-0.012 0.012],[lo(j) lo(j)],'-','Color',col,'LineWidth',1,'HandleVisibility','off');
        plot(ax,x(j)+[-0.012 0.012],[hi(j) hi(j)],'-','Color',col,'LineWidth',1,'HandleVisibility','off');
    end
    hs(end+1) = plot(ax,x,y,['-' m],'Color',col,'MarkerFaceColor',col,'MarkerSize',4.5,'LineWidth',1.3); %#ok<AGROW>
    hl{end+1} = q.name; %#ok<AGROW>
end
if ~isempty(hs)
    lg = legend(ax,hs,hl,'Location','north','Orientation','horizontal','Box','off', ...
        'FontSize',S.fontSize-0.5);
    try, set(lg,'Color','none'); catch, end
end
nPts = sum(arrayfun(@(q) sum(q.nTrials>0), R.cond));
if nPts <= 1
    text(ax,0.97,0.30,{'Single cue fraction recorded:','add runs via S.sweepRoot'},'Units','normalized', ...
        'HorizontalAlignment','right','Color',[0.4 0.4 0.4],'FontSize',S.fontSize-1);
end
nt = [R.cond.nTrials]; nt = nt(nt>0);
if ~isempty(nt)
    if all(nt==nt(1)), s = sprintf('n = %d trials per point; Wilson %g%% CI',nt(1),100*S.ciLevel);
    else, s = sprintf('n = %d to %d trials per point; Wilson %g%% CI',min(nt),max(nt),100*S.ciLevel); end
    text(ax,1.0,1.02,s,'Units','normalized','FontSize',S.fontSize-1.5,'Color',[0.35 0.35 0.35], ...
        'VerticalAlignment','bottom','HorizontalAlignment','right');
end
set(ax,'XLim',[0.05 0.95],'YLim',[0 1.36],'XTick',0.1:0.1:0.9,'YTick',0:0.2:1,'FontSize',S.fontSize);
xlabel(ax,'Fraction of assembly cued'); ylabel(ax,'Successful completion probability');
hold(ax,'off');
end
