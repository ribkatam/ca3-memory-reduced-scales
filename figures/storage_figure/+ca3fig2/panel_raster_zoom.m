function panel_raster_zoom(fig,T,R,S,C,L)
%PANEL_RASTER_ZOOM Spike raster around the cue.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
ex = R.exampleTrial;
seqMode = ~isfield(S,'sequenceRaster') || S.sequenceRaster;
if isfield(S,'rasterStyle') && strcmpi(S.rasterStyle,'ids')
    raster_ids(fig,T,S,C,L,ex); return;   % neuron-ID axis, as the rasters of Figure 1
end

nPC = T.n(1);
used = zeros(0,1);
G = {}; lab = {}; col = {};
for p = 1:numel(T.assemblies)
    a = T.assemblies{p}(:); c = T.cues{p}(:);
    cued = setdiff(c,used,'stable'); used = [used; cued]; %#ok<AGROW>
    unc  = setdiff(setdiff(a,c,'stable'),used,'stable'); used = [used; unc]; %#ok<AGROW>
    G{end+1} = cued; lab{end+1} = sprintf('P%d cued (%d)',p,numel(cued)); col{end+1} = C.cued; %#ok<AGROW>
    G{end+1} = unc;  lab{end+1} = sprintf('P%d uncued (%d)',p,numel(unc)); col{end+1} = C.uncued; %#ok<AGROW>
end
bg = setdiff((0:nPC-1)',used);
if isfinite(S.nNonTargetRaster) && numel(bg) > S.nNonTargetRaster
    nb = numel(bg); bg = bg(unique(round(linspace(1,nb,S.nNonTargetRaster))));
    bgLab = {'Other','pyramidal',sprintf('(%d of %d)',numel(bg),nb)};
else
    bgLab = {'Other','pyramidal',sprintf('(%d)',numel(bg))};
end
G{end+1} = bg; lab{end+1} = bgLab; col{end+1} = C.nontarget;
G{end+1} = (nPC:sum(T.n(1:2))-1)'; lab{end+1} = sprintf('Basket (%d)',T.n(2)); col{end+1} = C.basket;
mfa = (sum(T.n(1:2)):sum(T.n)-1)';
if isfield(S,'nMfaRaster') && isfinite(S.nMfaRaster) && numel(mfa) > S.nMfaRaster
    nm = numel(mfa); mfa = mfa(unique(round(linspace(1,nm,S.nMfaRaster))));
    mfaLab = sprintf('MFA ORDEN (%d of %d)',numel(mfa),nm);
else
    mfaLab = sprintf('MFA ORDEN (%d)',T.n(3));
end
G{end+1} = mfa; lab{end+1} = mfaLab; col{end+1} = C.mfa;
nG = numel(G);
gap = 2;
row = nan(sum(T.n),1); bounds = zeros(nG,2); y = 1;
for g = 1:nG
    ids = G{g};
    if isempty(ids), bounds(g,:) = [y y]; continue; end
    row(ids+1) = y:y+numel(ids)-1;
    bounds(g,:) = [y-0.5 y+numel(ids)-0.5];
    y = y + numel(ids) + gap;
end
maxY = y - gap;

if seqMode
    seq = T.trials([T.trials.repetition]==ex.repetition);
    [~,o] = sort([seq.onsetMs]); seq = seq(o);
    t0 = seq(1).onsetMs;
    wFull = [-S.sequencePreMs, seq(end).onsetMs - t0 + S.sequencePostMs];
    cueOn = [seq.onsetMs] - t0; cueLab = arrayfun(@(s) sprintf('P%d cue',s.pattern),seq,'UniformOutput',false);
    xlabFull = sprintf('Time after first cue onset (ms), repetition %d',ex.repetition);
else
    t0 = ex.onsetMs; wFull = S.fullRasterWindowMs; cueOn = 0; cueLab = {sprintf('Cue (%g ms)',T.cueDurationMs)};
    xlabFull = 'Time after cue onset (ms)';
end
exOff = ex.onsetMs - t0;                 % example cue onset on the full-raster time axis

nzNon = 30; if isfield(S,'zoomNonTarget'), nzNon = S.zoomNonTarget; end
zNon = setdiff((0:nPC-1)',ex.assembly(:));
if numel(zNon) > nzNon, zNon = zNon(unique(round(linspace(1,numel(zNon),nzNon)))); end
GZ  = {ex.cue(:), setdiff(ex.assembly(:),ex.cue(:)), zNon, G{end-1}, G{end}};
colZ = {C.cued, C.uncued, C.nontarget, C.basket, C.mfa};
labZ = {'Cued','Uncued',{'Other','PCs'},'Basket','MFA ORDEN'};   % caption: zoom shows S.zoomNonTarget other PCs
zstep = [3 3 1 2 2];
[rowZ,boundsZ,maxYZ] = layout_rows(GZ,sum(T.n),3,zstep);
zlw = 0.9; if isfield(S,'zoomTickWidth'), zlw = S.zoomTickWidth; end
dot = [5 9]; if isfield(S,'rasterDotSize') && numel(S.rasterDotSize)==2, dot = S.rasterDotSize; end
zoomFull = exOff + S.zoomWindowMs;

showZoom = ~isfield(S,'showZoom') || S.showZoom;    % false: whole test phase only (the single-cue
nz = 1 + showZoom;                                   % view is in the across-scales figure)
axl = zeros(1,nz);
for z = 1:nz
    if z==1
        pos = L.full; w = wFull; tz = T.spikes(:,2) - t0; on = cueOn; cl = cueLab;
        Gz = G; colz = col; rowz = row; bz = bounds; my = maxY;
    else
        pos = L.zoom; w = S.zoomWindowMs; tz = T.spikes(:,2) - ex.onsetMs; on = 0;
        cl = {sprintf('Cue (%g ms)',T.cueDurationMs)};
        Gz = GZ; colz = colZ; rowz = rowZ; bz = boundsZ; my = maxYZ;
    end
    ax = axes('Parent',fig,'Position',pos); hold(ax,'on'); axl(z) = ax;
    for k = 1:numel(on)
        patch(ax,on(k)+[0 T.cueDurationMs T.cueDurationMs 0],[0 0 my+1 my+1],C.cueShade, ...
            'EdgeColor','none','HandleVisibility','off');
        if z==2 && isfield(R,'retrievalWindowMs')      % response window (darker), zoom only
            rw = R.retrievalWindowMs;
            patch(ax,on(k)+rw([1 2 2 1]),[0 0 my+1 my+1],0.86*C.cueShade, ...
                'EdgeColor','none','HandleVisibility','off');
        end
        if z==1
            text(ax,on(k)+T.cueDurationMs/2,-1,cl{k},'HorizontalAlignment','center','VerticalAlignment','bottom', ...
                'FontSize',S.fontSize-1,'Clipping','off');
        end
    end
    in = tz>=w(1) & tz<=w(2);
    for g = 1:numel(Gz)
        keep = in & ismember(T.spikes(:,1),Gz{g});
        if z==1
            plot(ax,tz(keep),rowz(T.spikes(keep,1)+1),'.','Color',colz{g},'MarkerSize',dot(1));
        else
            hz = 0.42*zstep(g);
            yk = rowz(T.spikes(keep,1)+1); tk = tz(keep);
            X = [tk(:)'; tk(:)'; nan(1,numel(tk))]; Y = [yk(:)'-hz; yk(:)'+hz; nan(1,numel(tk))];
            plot(ax,X(:),Y(:),'-','Color',colz{g},'LineWidth',zlw);
        end
    end
    set(ax,'YDir','reverse','YLim',[0 my+1],'XLim',w,'YTick',[],'YColor','none','FontSize',S.fontSize);
    for g = 1:numel(Gz)
        xb = w(1) - 0.008*diff(w);
        plot(ax,[xb xb],bz(g,:),'-','Color',colz{g},'LineWidth',1,'Clipping','off');
        if z==1
            text(ax,xb-0.006*diff(w),mean(bz(g,:)),lab{g},'Color',colz{g}, ...
                'HorizontalAlignment','right','VerticalAlignment','middle','Clipping','off', ...
                'FontSize',S.fontSize-1.5);
        else
            text(ax,xb-0.012*diff(w),mean(bz(g,:)),labZ{g},'Color',colz{g}, ...
                'HorizontalAlignment','right','VerticalAlignment','middle','Clipping','off', ...
                'FontSize',S.fontSize-2);
        end
    end
    if z==1
        xlabel(ax,xlabFull);
        if showZoom
            plot(ax,zoomFull([1 2 2 1 1]),[0 0 maxY+1 maxY+1 0],'--','Color',[0.2 0.2 0.2],'LineWidth',0.6);
        end
    else
        xlabel(ax,'Time after cue onset (ms)');
        title(ax,{sprintf('Zoomed view: pattern %d cue',ex.pattern), ...
            '(shaded: cue; darker: response window)'}, ...
            'FontWeight','bold','FontSize',S.fontSize-0.5);
    end
    hold(ax,'off');
end
if ~showZoom, return; end
p1 = get(axl(1),'Position'); p2 = get(axl(2),'Position');
x1 = p1(1) + (zoomFull(2)-wFull(1))/diff(wFull)*p1(3);
cx = axes('Parent',fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1],'HitTest','off');
hold(cx,'on');
plot(cx,[x1 p2(1)-0.008],[p1(2)+p1(4) p2(2)+p2(4)],'--','Color',[0.6 0.6 0.6]);
plot(cx,[x1 p2(1)-0.008],[p1(2) p2(2)],'--','Color',[0.6 0.6 0.6]);
try, uistack(cx,'bottom'); catch, end
end

function raster_ids(fig,T,S,C,L,ex)
seq = T.trials([T.trials.repetition]==ex.repetition);
[~,o] = sort([seq.onsetMs]); seq = seq(o);
t0 = seq(1).onsetMs;
w = [-S.sequencePreMs, seq(end).onsetMs - t0 + S.sequencePostMs];
nPC = T.n(1); nTot = sum(T.n);
cls = ones(nTot,1);                                    % 1 other PC
cls(nPC+1:nPC+T.n(2)) = 4;                             % basket
cls(nPC+T.n(2)+1:nTot) = 5;                            % MFA ORDEN
for p = 1:numel(T.assemblies)
    cls(double(T.assemblies{p}(:))+1) = 3;             % uncued assembly cells
    cls(double(T.cues{p}(:))+1) = 2;                   % cued cells
end
cols = {C.nontarget, C.cued, C.uncued, C.basket, C.mfa};
msz  = [3 5 5 4 4];
ax = axes('Parent',fig,'Position',L.full); hold(ax,'on');
yl = [-1 nTot];
for k = 1:numel(seq)
    on = seq(k).onsetMs - t0;
    patch(ax,on+[0 T.cueDurationMs T.cueDurationMs 0],yl([1 1 2 2]),C.cueShade,'EdgeColor','none');
    a = double(T.assemblies{seq(k).pattern}(:));
    text(ax,on+T.cueDurationMs+6,mean([min(a) max(a)]),sprintf('A%d',seq(k).pattern), ...
        'FontWeight','bold','Color',0.8*C.cued,'VerticalAlignment','middle','FontSize',S.fontSize-1);
end
tz = T.spikes(:,2) - t0; in = tz>=w(1) & tz<=w(2);
id = double(T.spikes(:,1));
for g = [1 4 5 3 2]                                    % assembly cells drawn last
    keep = in & cls(id+1)==g;
    plot(ax,tz(keep),id(keep),'.','Color',cols{g},'MarkerSize',msz(g));
end
set(ax,'XLim',w,'YLim',yl,'YTick',[0 nPC],'Box','off','TickDir','out','Layer','top','FontSize',S.fontSize);
xlabel(ax,'Time after first cue onset (ms)'); ylabel(ax,'Neuron ID');
lab = {'Other PCs','Cued','Uncued','Basket','MFA ORDEN'};
kx = w(2) + 0.012*diff(w);
for g = 1:5
    ky = yl(2) - (g-0.5)*diff(yl)/7;
    plot(ax,kx,ky,'.','Color',cols{g},'MarkerSize',12,'Clipping','off');
    text(ax,kx+0.012*diff(w),ky,lab{g},'FontSize',S.fontSize-1,'VerticalAlignment','middle','Clipping','off');
end
end

function [row,bounds,maxY] = layout_rows(G,nTot,gap,step)
row = nan(nTot,1); bounds = zeros(numel(G),2); y = 1;
for g = 1:numel(G)
    ids = G{g}(:);
    if isempty(ids), bounds(g,:) = [y y]; continue; end
    ys = y + (0:numel(ids)-1)*step(g);
    row(ids+1) = ys;
    bounds(g,:) = [ys(1)-0.5*step(g) ys(end)+0.5*step(g)];
    y = ys(end) + step(g) + gap;
end
maxY = y - gap;
end
