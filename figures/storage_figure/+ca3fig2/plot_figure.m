function fig = plot_figure(T,W,R,S)
%PLOT_FIGURE Weight panel of the storage figure (Figure 2D, Supplementary Figures S1 and S2).
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
if isfield(S,'parent') && ~isempty(S.parent)
    fig = S.parent;               % a uipanel (or figure) of a combined figure; S.figureSizeCm = its size
    hf = ancestor(fig,'figure');
else
    fig = figure('Color','w','WindowStyle','normal','Units','centimeters','Position',[1 1 S.figureSizeCm], ...
        'PaperUnits','centimeters','PaperSize',S.figureSizeCm, ...
        'PaperPosition',[0 0 S.figureSizeCm],'InvertHardcopy','off');
    hf = fig;
end
set(hf,'DefaultAxesFontName',S.fontName,'DefaultAxesFontSize',S.fontSize, ...
    'DefaultTextFontName',S.fontName,'DefaultTextFontSize',S.fontSize, ...
    'DefaultAxesLineWidth',0.5,'DefaultAxesTickDir','out', ...
    'DefaultAxesTickLength',[0.015 0.015],'DefaultAxesBox','off');

C = struct('cued',[0.13 0.40 0.80], 'uncued',[0.55 0.17 0.75], ...
    'nontarget',[0.45 0.45 0.45], 'basket',[0.85 0.15 0.15], 'mfa',[0.10 0.55 0.20], ...
    'trained',[0.10 0.55 0.30], 'untrained',[0.55 0.55 0.55], 'cueShade',[0.80 0.89 0.97]);

L.frame.A  = [0.008 0.700 0.984 0.292];
L.frame.B  = [0.008 0.365 0.984 0.327];
pmode = 'training'; if isfield(S,'panelDMode') && ~isempty(S.panelDMode), pmode = lower(S.panelDMode); end
trainOnly = strcmp(pmode,'training');
mech = strcmp(pmode,'mechanism');
d2 = 'training'; if isfield(S,'panelD2') && ~isempty(S.panelD2), d2 = lower(S.panelD2); end
noBottom = strcmp(pmode,'none');   % weights and raster only (the sweeps are in the limits row)
if noBottom
    L.frame.A = [0.008 0.515 0.984 0.477];
    L.frame.B = [0.008 0.008 0.984 0.499];
elseif trainOnly
    L.frame.C1 = [0.008 0.008 0.984 0.350];
elseif mech
    L.frame.C1 = [0.008 0.008 0.385 0.350];
    L.frame.C2 = [0.400 0.008 0.592 0.350];
else
    L.frame.C1 = [0.008 0.008 0.560 0.350];
    L.frame.C2 = [0.575 0.008 0.417 0.350];
end

mw = 0.118; mh = mw*S.figureSizeCm(1)/S.figureSizeCm(2);
L.A.maps = [0.066 0.778 mw mh]; L.A.gap = 0.020;
L.A.evo  = [0.735 0.790 0.235 0.130];
L.C.full = [0.105 0.420 0.555 0.225];
L.C.zoom = [0.745 0.420 0.235 0.205];
if noBottom
    mh = 0.245; mw = mh*S.figureSizeCm(2)/S.figureSizeCm(1);
    L.A.maps = [0.066 0.630 mw mh]; L.A.gap = 0.022;
    L.A.evo  = [0.860 0.645 0.125 0.215];
    L.C.full = [0.175 0.135 0.805 0.310];
    if isfield(S,'weightsOnly') && S.weightsOnly      % weights only (the rasters are a row of their own)
        L.frame = struct('A',[0.008 0.008 0.984 0.984]);
        mh = 0.48; mw = mh*S.figureSizeCm(2)/S.figureSizeCm(1);
        L.A.maps = [0.080 0.28 mw mh]; L.A.gap = 0.022;
        L.A.evo  = [0.860 0.28 0.120 0.48];
    end
    if isfield(S,'rasterFirst') && S.rasterFirst      % raster on top, weights below
        L.frame.A = [0.008 0.008 0.984 0.499];
        L.frame.B = [0.008 0.515 0.984 0.477];
        L.A.maps(2) = 0.125; L.A.evo(2) = 0.140;
        L.C.full = [0.085 0.615 0.800 0.315];
    end
end
if isfield(S,'showZoom') && ~S.showZoom && ~noBottom
    L.C.full(3) = 0.860;        % whole row for the full raster
end
if trainOnly
    L.D1 = [0.150 0.080 0.700 0.215];         % two plots side by side, whole row
elseif mech
    L.D1 = [0.090 0.080 0.215 0.205];
    if strcmp(d2,'latency')
        L.D2 = [0.460 0.080 0.300 0.215];
    else
        L.D2 = [0.480 0.080 0.490 0.215];     % two plots side by side
    end
else
    L.D1 = [0.065 0.075 0.480 0.215];
    L.D2 = [0.640 0.075 0.335 0.215];
end

ov = axes('Parent',fig,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1],'HitTest','off');
hold(ov,'on');
f = fieldnames(L.frame);
for k = 1:numel(f) * (isfield(S,'frames') && S.frames)   % grey boxes only when S.frames
    p = L.frame.(f{k});
    plot(ov,[p(1) p(1)+p(3) p(1)+p(3) p(1) p(1)],[p(2) p(2) p(2)+p(4) p(2)+p(4) p(2)], ...
        '-','Color',[0.82 0.82 0.82],'LineWidth',0.6);
end
lt = 'ABCD'; if isfield(S,'panelLetters') && ~isempty(S.panelLetters), lt = S.panelLetters; end
if isfield(S,'rasterFirst') && S.rasterFirst, lt([1 2]) = lt([2 1]); end   % raster gets the first letter
header(ov,L.frame.A,lt(1),'Recurrent synaptic weights during training',S);
if isfield(L.frame,'B'), header(ov,L.frame.B,lt(2),'Spike raster during partial-cue retrieval',S); end
if noBottom
elseif trainOnly
    header(ov,L.frame.C1,lt(3),'Reconstruction against training presentations',S);
elseif mech
    header(ov,L.frame.C1,lt(3),'(i) Retrieval is assembly-specific',S);
    if strcmp(d2,'latency')
        header(ov,L.frame.C2,'','(ii) Learned input from cued neurons predicts recruitment',S);
    elseif strcmp(d2,'training')
        header(ov,L.frame.C2,'','(ii) Reconstruction against training',S);
    else
        header(ov,L.frame.C2,'','(ii) Reconstruction before and after training',S);
    end
else
    header(ov,L.frame.C1,lt(3),'(i) Time course of assembly recruitment',S);
    header(ov,L.frame.C2,'','(ii) Retrieval performance versus cue fraction',S);
end

ca3fig2.panel_weights(fig,W,T,S,L.A);
if ~(isfield(S,'weightsOnly') && S.weightsOnly), ca3fig2.panel_raster_zoom(fig,T,R,S,C,L.C); end
if noBottom
elseif trainOnly
    ca3fig2.panel_training(fig,R,S,C,L.D1);
elseif mech
    ca3fig2.panel_mechanism(fig,T,R,R.inputLatency,S,C,L.D1,L.D2);
else
    ca3fig2.panel_quant(fig,R,S,C,L.D1,L.D2);
end
try, uistack(ov,'bottom'); catch, end
end

function header(ax,frame,letter,title,S)
ls = S.fontSize + 4; if isfield(S,'letterSize') && ~isempty(S.letterSize), ls = S.letterSize; end
ts = S.fontSize + 1; if isfield(S,'titleSize') && ~isempty(S.titleSize), ts = S.titleSize; end
x = frame(1) + 0.008; y = frame(2) + frame(4) - 0.008;
if ~isempty(letter)
    text(ax,x,y,letter,'FontWeight','bold','FontSize',ls,'VerticalAlignment','top', ...
        'FontName',S.fontName);
    x = x + 0.026*ls/11;
end
text(ax,x,y-0.002,title,'FontWeight','bold','FontSize',ts,'VerticalAlignment','top', ...
    'FontName',S.fontName,'Interpreter','none');
end
