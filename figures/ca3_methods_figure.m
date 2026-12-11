function fig = ca3_methods_figure(opts, outFile)
%CA3_METHODS_FIGURE Figure 1: network architecture, protocol and search procedure.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

if nargin < 1, opts = []; end
if nargin < 2, outFile = ''; end

wIn = 17.7 / 2.54;
hA  = wIn * 6.0 / 12.0;             % panel A canvas is 12 x 6.0 data units
yLoB = 4.65;                        % panel B: phases and stimulus traces, rows 4.65 to 8.2 of its canvas
hB  = wIn * (8.2 - yLoB) / 14.0;    % panel B canvas is 14 wide
hC  = wIn * 2.35 / 14.0;            % panel C canvas is 14 x 2.35
gap = 0.08;                         % inches between the panels
H   = hA + gap + hB + gap + hC;

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 wIn H], ...
             'InvertHardcopy', 'off', 'PaperUnits', 'inches', 'PaperSize', [wIn H], ...
             'PaperPositionMode', 'manual', 'PaperPosition', [0 0 wIn H]);

if isempty(opts), opts = struct(); end
if ~isfield(opts, 'yLo'), opts.yLo = yLoB; end
A_ca3_architecture([], '', fig, [0, (hC + gap + hB + gap)/H, 1, hA/H]);
B_ca3_protocol(opts,   '', fig, [0, (hC + gap)/H,            1, hB/H]);
C_workflow(fig, [0, 0, 1, hC/H]);

if ~isempty(outFile), exportFigure(fig, outFile); end
end

function fig = A_ca3_architecture(pal, outFile, fig, pos)

if nargin < 1 || isempty(pal), pal = A_defaultPalette(); end
if nargin < 2, outFile = ''; end
S = A_styleSettings();

if nargin < 3 || isempty(fig)
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 17.7/2.54 17.7/2.54*6.4/12], ...
                 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');
    pos = [0 0 1 1];
end
ax = axes('Parent', fig, 'Position', pos);
hold(ax, 'on'); axis(ax, 'equal'); axis(ax, 'off');
set(ax, 'XLim', [-5.4 6.6], 'YLim', [-3.00 3.00]);

P(1) = A_pop('Pyramidal cells (PC)',     162, 81.8, [ 0.00  0.75], 1.05, pal.pc,   false);
P(2) = A_pop('Basket interneurons',       10,  5.1, [-2.80 -1.75], 0.72, pal.bc,   false);
P(3) = A_pop('MFA ORDEN interneurons',    26, 13.1, [ 2.80 -1.75], 0.72, pal.mfa,  false);
centroid = mean(cat(1, P.c), 1);

E = { 1 2 'exc';  1 2 'stp';  2 1 'inh';  2 1 'stp';   % PC  <-> Basket
      1 3 'exc';  1 3 'stp';  3 1 'inh';  3 1 'stp';   % PC  <-> MFA-ORDEN
      2 3 'inh';  2 3 'stp';  3 2 'inh';  3 2 'stp' }; % Basket <-> MFA-ORDEN

L = { 1 'stdp'; 1 'exc'; 1 'stp';
      2 'inh';  2 'stp';
      3 'inh';  3 'stp' };

for k = 1:numel(P)
    A_drawPopulation(ax, P(k), pal, S);
end

pairs = unique(sort(cell2mat(E(:, 1:2)), 2), 'rows');
for p = 1:size(pairs, 1)
    a = pairs(p, 1); b = pairs(p, 2);
    rows = find((cell2mat(E(:,1)) == a & cell2mat(E(:,2)) == b) | ...
                (cell2mat(E(:,1)) == b & cell2mat(E(:,2)) == a));
    fwd = rows(cell2mat(E(rows,1)) == a);
    bwd = rows(cell2mat(E(rows,1)) == b);
    fwd = A_orderLanes(E, fwd, 'outerFirst');
    bwd = A_orderLanes(E, bwd, 'innerFirst');
    nF = numel(fwd); nB = numel(bwd);
    offs = [ (nF:-1:1) - 0.5 + S.dirGap, -((1:nB) - 0.5) - S.dirGap ] * S.laneSpacing;
    lanes = [fwd(:); bwd(:)];
    for q = 1:numel(lanes)
        e = lanes(q);
        A_drawBundleEdge(ax, P(a), P(b), E{e,1} == a, offs(q), E{e,3}, centroid, pal, S);
    end
end

for k = 1:numel(P)
    idx = find(cell2mat(L(:,1)) == k);
    for j = 1:numel(idx)
        rho0 = P(k).r * S.loopRho0;
        rho  = rho0 + (j-1) * S.loopRhoStep;
        A_drawSelfLoop(ax, P(k), rho0, rho, L{idx(j), 2}, centroid, pal, S);
    end
end

A_drawLabel(ax, P(1), [-1.30  2.05], 'right',  pal, S);
A_drawLabel(ax, P(2), [P(2).c(1)  P(2).c(2) - P(2).r - 0.30], 'center', pal, S);
A_drawLabel(ax, P(3), [P(3).c(1)  P(3).c(2) - P(3).r - 0.30], 'center', pal, S);

text(-5.30, 2.85, 'A', 'Parent', ax, 'FontName', S.font, 'FontSize', S.fsLetter, ...
     'FontWeight', 'bold', 'Color', pal.text, 'VerticalAlignment', 'middle');
text(-4.95, 2.85, 'Reduced CA3 network architecture', 'Parent', ax, ...
     'FontName', S.font, 'FontSize', S.fsTitle, 'FontWeight', 'bold', 'Color', pal.text, ...
     'VerticalAlignment', 'middle');

A_drawIO(ax, P(1), pal, S);

A_drawKey(ax, [3.50 -1.08 3.02 1.30], pal, S);

if ~isempty(outFile)
    exportFigure(fig, outFile);
end
end

function pal = A_defaultPalette()
pal.pc      = hex2rgb('#2166CC');   % pyramidal cells (= "P cued" blue)
pal.bc      = hex2rgb('#D92626');   % basket interneurons (raster red)
pal.mfa     = hex2rgb('#1A8C33');   % MFA-ORDEN interneurons (raster green)

pal.exc     = hex2rgb('#2166CC');   % excitatory projection
pal.inh     = hex2rgb('#E08214');   % inhibitory projection (orange: distinct from the basket red)
pal.io      = hex2rgb('#212121');   % external input and readout arrows
pal.stdp    = hex2rgb('#8C2BBF');   % STDP (= "P uncued" purple, dashed)
pal.stp     = hex2rgb('#212121');   % short-term plasticity

pal.text    = hex2rgb('#212121');
pal.subtext = hex2rgb('#737373');   % "Other pyramidal" gray
pal.rule    = hex2rgb('#D1D1D1');
pal.panel   = hex2rgb('#FFFFFF');
pal.panelEdge = hex2rgb('#D1D1D1');
pal.frame   = hex2rgb('#D1D1D1');   % panel border (results figure)
end

function S = A_styleSettings()
S.font        = 'Times New Roman';   % same serif as the results figure
S.fs          = 8;       % printed sizes (pt): text, titles, panel letters
S.fsTitle     = 9;
S.fsLetter    = 11;
S.lwSign      = 2.0;     % excitatory / inhibitory line width
S.lwSTP       = 1.4;
S.lwSTDP      = 1.6;
S.headLen     = 0.17;    % arrowhead length (data units)
S.headWid     = 0.075;   % arrowhead half-width
S.dotR        = 0.055;   % inhibitory end-dot radius
S.laneSpacing = 0.14;    % spacing between parallel edges in a bundle
S.dirGap      = 0.25;    % extra gap between the two directions (in lanes)
S.bend        = 0.07;    % outward bow of bundles (fraction of length)
S.gapStart    = 0.06;    % clearance from source rim
S.gapEnd      = 0.04;    % clearance from target rim
S.loopRho0    = 0.36;    % innermost self-loop radius (x population r)
S.loopRhoStep = 0.17;    % added radius per nested loop
S.loopPush    = 0.30;    % loop centre offset beyond rim (x loop radius)
end

function s = A_pop(name, n, pct, c, r, col, dashed)
s.name = name; s.n = n; s.pct = pct; s.c = c; s.r = r; s.col = col; s.dashed = dashed;
end

function A_drawPopulation(ax, p, pal, S) %#ok<INUSL>
th = linspace(0, 2*pi, 200);
A_fillCircle(ax, p.c, p.r * 1.07, tint(p.col, 0.93), 'none');
A_fillCircle(ax, p.c, p.r,        tint(p.col, 0.86), 'none');
ls = '-'; if p.dashed, ls = '--'; end
line(p.c(1) + p.r*cos(th), p.c(2) + p.r*sin(th), 'Parent', ax, ...
     'Color', p.col, 'LineWidth', 1.6, 'LineStyle', ls);

if p.n > 12
    pts = A_sunflower(min(p.n, 34), 0.80 * p.r);   % representative subsample
else
    m = p.n - 1;                               % ring + one centre neuron
    a = pi/2 + (0:m-1) * 2*pi/m;
    pts = [0 0; 0.56*p.r*cos(a(:)) 0.56*p.r*sin(a(:))];
end
pts = pts + p.c;

plot(ax, pts(:,1), pts(:,2), 'o', 'MarkerSize', 4, ...
     'MarkerFaceColor', p.col, 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
end

function pts = A_sunflower(n, R)
ga = pi * (3 - sqrt(5));
i = (1:n)';
rr = R * sqrt((i - 0.5) / n);
pts = [rr .* cos(i*ga), rr .* sin(i*ga)];
end

function A_drawLabel(ax, p, xy, halign, pal, S)
text(xy(1), xy(2), p.name, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fsTitle, ...
     'FontWeight', 'bold', 'Color', shade(p.col, 0.15), ...
     'HorizontalAlignment', halign, 'VerticalAlignment', 'top');
end

function lanes = A_orderLanes(E, rows, mode)
isSTP = strcmp(E(rows, 3), 'stp');
if strcmp(mode, 'outerFirst')
    lanes = [rows(isSTP); rows(~isSTP)];
else
    lanes = [rows(~isSTP); rows(isSTP)];
end
end

function A_drawBundleEdge(ax, A, B, aToB, off, kind, centroid, pal, S)
u = (B.c - A.c) / norm(B.c - A.c);
n = [-u(2) u(1)];
mid = (A.c + B.c) / 2;
if dot(n, mid - centroid) < 0, n = -n; end   % lanes / bow point outward
off = off * 1;                                 % positive = outer side
len = norm(B.c - A.c);

pa = A.c + n*off + u*(sqrt(A.r^2 - off^2));
pb = B.c + n*off - u*(sqrt(B.r^2 - off^2));
ctrl = (pa + pb)/2 + n * S.bend * len;

if aToB, P0 = pa; P2 = pb; else, P0 = pb; P2 = pa; end
t = linspace(0, 1, 80)';
C = (1-t).^2 .* P0 + 2*(1-t).*t .* ctrl + t.^2 .* P2;
C = A_trimPath(C, S.gapStart, S.gapEnd);
A_drawPath(ax, C, kind, pal, S);
end

function A_drawSelfLoop(ax, p, rho0, rho, kind, centroid, pal, S)
u = p.c - centroid; u = u / norm(u);
if norm(p.c - centroid) < 1e-6, u = [0 1]; end
if abs(u(1)) < 0.3, u = [0 1]; end                % PC loop straight up
if abs(u(2)) < 0.9 && abs(u(1)) >= 0.3, u = [sign(u(1)) 0]; end
R  = p.r + S.gapEnd;
Dc = R + S.loopPush * rho0;
Lc = p.c + Dc * u;
a  = (Dc^2 + rho^2 - R^2) / (2*Dc);
beta = acos(max(-1, min(1, a / rho)));
phi0 = atan2(-u(2), -u(1));
phi  = linspace(phi0 + beta, phi0 + 2*pi - beta, 140)';
C = [Lc(1) + rho*cos(phi), Lc(2) + rho*sin(phi)];
if u(1) >= 0, C = flipud(C); end                  % mirror-symmetric arrivals
A_drawPath(ax, C, kind, pal, S);
end

function C = A_trimPath(C, g0, g1)
s = [0; cumsum(hypot(diff(C(:,1)), diff(C(:,2))))];
keep = s >= g0 & s <= s(end) - g1;
C = C(keep, :);
end

function A_drawPath(ax, C, kind, pal, S)
tip = C(end, :);
k = max(1, size(C,1) - 4);
d = tip - C(k, :); d = d / norm(d);

switch kind
    case 'exc'
        col = pal.exc;  lw = S.lwSign; ls = '-';  back = S.headLen * 0.75;
    case 'inh'
        col = pal.inh;  lw = S.lwSign; ls = '-';  back = S.dotR * 1.5;
    case 'stp'
        col = pal.stp;  lw = S.lwSTP;  ls = '-';  back = S.headLen * 0.9;
    case 'stdp'
        col = pal.stdp; lw = S.lwSTDP; ls = '--'; back = S.headLen * 0.4;
end
s = [0; cumsum(hypot(diff(C(:,1)), diff(C(:,2))))];
Cl = C(s <= s(end) - back, :);
line(Cl(:,1), Cl(:,2), 'Parent', ax, 'Color', col, 'LineWidth', lw, 'LineStyle', ls);
A_drawHead(ax, tip, d, kind, pal, S);
end

function A_drawHead(ax, tip, d, kind, pal, S)
n = [-d(2) d(1)];
h = S.headLen; w = S.headWid;
switch kind
    case 'exc'
        A_tri(ax, tip, d, n, h, w, pal.exc, pal.exc, 1.0);
    case 'inh'
        A_fillCircle(ax, tip - d*S.dotR, S.dotR, pal.inh, pal.inh);
    case 'stp'
        A_stealth(ax, tip - d*h*0.58, d, n, h*0.95, w*1.05, pal.stp);
        A_stealth(ax, tip,            d, n, h*0.95, w*1.05, pal.stp);
    case 'stdp'
        A_tri(ax, tip, d, n, h, w, [1 1 1], pal.stdp, S.lwSTDP);
end
end

function A_tri(ax, tip, d, n, h, w, fc, ec, lw)
b = tip - d*h;
V = [tip; b + n*w; b - n*w];
h = patch('XData', V(:,1), 'YData', V(:,2), 'FaceColor', fc, 'EdgeColor', ec, ...
          'LineWidth', lw, 'Parent', ax);
if isprop(h, 'LineJoin'), set(h, 'LineJoin', 'miter'); end   % MATLAB only
end

function A_stealth(ax, tip, d, n, h, w, col)
b = tip - d*h;
V = [tip; b + n*w; tip - d*h*0.62; b - n*w];
hp = patch('XData', V(:,1), 'YData', V(:,2), 'FaceColor', col, 'EdgeColor', col, ...
           'LineWidth', 0.6, 'Parent', ax);
if isprop(hp, 'LineJoin'), set(hp, 'LineJoin', 'miter'); end
end

function C_workflow(fig, pos)
W = 14; H = 2.35;
ax = axes('Parent', fig, 'Position', pos); hold(ax, 'on'); axis(ax, 'off');
set(ax, 'XLim', [0 W], 'YLim', [0 H]);
font = 'Times New Roman'; ink = hex2rgb('#212121'); sub = hex2rgb('#4D4D4D');
text(0.10, 2.18, 'C', 'Parent', ax, 'FontName', font, 'FontSize', 11, 'FontWeight', 'bold', ...
     'Color', ink, 'VerticalAlignment', 'middle');
text(0.45, 2.18, 'Search and evaluation procedure', 'Parent', ax, 'FontName', font, 'FontSize', 9, ...
     'FontWeight', 'bold', 'Color', ink, 'VerticalAlignment', 'middle');
grey = hex2rgb('#737373'); blue = hex2rgb('#2166CC'); green = hex2rgb('#1A8C33');
boxes = { ...
  'Large-scale model', {'84,053 cells, 8 types', 'Kopsick et al. (2024)'}, grey; ...
  'Log scaling',       {'s = 10^{-4}, 10^{-3}, 10^{-2}', '3 cell types'}, blue; ...
  'Bayesian search',   {'200 trials, seed 10', '26 parameters', 'J = B + M + R'}, blue; ...
  'Selection',         {'top 3 trials', 'seeds 6 to 10', 'best 0.5 B + 0.5 M'}, blue; ...
  'Evaluation',        {'seeds 11 to 20', 'four protocol tests', 'vs. large-scale model'}, green};
sec = {'Sec. 2.1, 2.3-2.6', 'Sec. 2.2', 'Sec. 2.9, 2.10', 'Sec. 2.11', 'Sec. 2.7, 2.8, 2.11, 2.12'};
n = size(boxes, 1); gap = 0.42; bw = (W - 0.2 - gap * (n - 1)) / n; y0 = 0.08; y1 = 1.86;
for k = 1:n
    x0 = 0.10 + (k - 1) * (bw + gap); col = boxes{k, 3};
    rectangle('Parent', ax, 'Position', [x0 y0 bw y1 - y0], 'Curvature', [0.06 0.12], ...
              'FaceColor', tint(col, 0.90), 'EdgeColor', col, 'LineWidth', 1.0);
    text(x0 + bw / 2, y1 - 0.30, boxes{k, 1}, 'Parent', ax, 'FontName', font, 'FontSize', 9, ...
         'FontWeight', 'bold', 'Color', shade(col, 0.25), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    L = boxes{k, 2};
    for i = 1:numel(L)
        text(x0 + bw / 2, y1 - 0.66 - (i - 1) * 0.34, L{i}, 'Parent', ax, 'FontName', font, 'FontSize', 8, ...
             'Color', sub, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
    text(x0 + bw / 2, y0 + 0.15, sec{k}, 'Parent', ax, 'FontName', font, 'FontSize', 8, 'FontAngle', 'italic', ...
         'Color', shade(col, 0.25), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Interpreter', 'none');
    if k < n
        xa = x0 + bw + 0.06; xb = x0 + bw + gap - 0.06; ym = (y0 + y1) / 2;
        line([xa xb - 0.12], [ym ym], 'Parent', ax, 'Color', grey, 'LineWidth', 1.4);
        patch('Parent', ax, 'XData', xb - [0 0.14 0.14], 'YData', ym + [0 0.08 -0.08], ...
              'FaceColor', grey, 'EdgeColor', grey);
    end
end
end

function A_drawIO(ax, pc, pal, S)
th = 158 * pi / 180;                                   % input enters the PC rim, upper left
tip = pc.c + (pc.r + 0.05) * [cos(th) sin(th)];
src = [-3.55 tip(2)];
line([src(1) tip(1) - 0.16], [src(2) tip(2)], 'Parent', ax, 'Color', pal.io, 'LineWidth', 2.0);
A_tri(ax, tip, [1 0], [0 1], S.headLen, S.headWid, pal.io, pal.io, 1.0);
text(src(1) - 0.08, src(2) + 0.13, 'Input: cue current', 'Parent', ax, 'FontName', S.font, ...
     'FontSize', S.fs, 'FontWeight', 'bold', 'Color', pal.io, 'HorizontalAlignment', 'right', ...
     'VerticalAlignment', 'middle');
text(src(1) - 0.08, src(2) - 0.17, sprintf('to assembly PCs\n(all in training,\nfirst half at retrieval)'), ...
     'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, 'Color', pal.subtext, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
th = 22 * pi / 180;                                    % readout leaves the PC rim, upper right
p0 = pc.c + (pc.r + 0.05) * [cos(th) sin(th)];
p1 = [3.35 p0(2)];
line([p0(1) p1(1) - 0.16], [p0(2) p1(2)], 'Parent', ax, 'Color', pal.io, 'LineWidth', 2.0);
A_tri(ax, p1, [1 0], [0 1], S.headLen, S.headWid, pal.io, pal.io, 1.0);
text(p1(1) + 0.10, p1(2) + 0.13, 'Output: PC spikes', 'Parent', ax, 'FontName', S.font, ...
     'FontSize', S.fs, 'FontWeight', 'bold', 'Color', pal.io, 'VerticalAlignment', 'middle');
text(p1(1) + 0.10, p1(2) - 0.17, sprintf('10 to 20 ms after cue onset\n(uncued assembly cells)'), ...
     'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, 'Color', pal.subtext, 'VerticalAlignment', 'top');
text(-5.30, -0.15, sprintf('Background noise:\nevery cell'), 'Parent', ax, 'FontName', S.font, ...
     'FontSize', S.fs, 'FontAngle', 'italic', 'Color', pal.subtext, 'VerticalAlignment', 'top');
end

function A_drawKey(ax, box, pal, S)
x0 = box(1); y0 = box(2); w = box(3); h = box(4);
rectangle('Position', [x0 y0 w h], 'Curvature', [0 0], ...
          'FaceColor', pal.panel, 'EdgeColor', pal.panelEdge, ...
          'LineWidth', 1.0, 'Parent', ax);
xl = x0 + 0.20; xs = x0 + 0.20; xe = x0 + 0.62; xt = x0 + 0.78;
y  = y0 + h + 0.05;                 % first row sits 0.25 below the top
items = {'exc', 'Excitatory'; 'inh', 'Inhibitory'; ...
         'stdp', 'STDP'; 'stp', 'Short-term plasticity (STP)'};
for i = 1:size(items, 1)
    y = y - 0.30;
    C = [linspace(xs, xe, 20)', y*ones(20,1)];
    A_drawPath(ax, C, items{i,1}, pal, S);
    text(xt, y, items{i,2}, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, ...
         'Color', pal.text, 'VerticalAlignment', 'middle');
end
end

function h = A_fillCircle(ax, c, r, fc, ec)
th = linspace(0, 2*pi, 120);
h = patch('XData', c(1) + r*cos(th), 'YData', c(2) + r*sin(th), ...
          'FaceColor', fc, 'EdgeColor', ec, 'LineWidth', 1.2, 'Parent', ax);
end

function fig = B_ca3_protocol(opts, outFile, fig, pos)

if nargin < 1 || isempty(opts), opts = struct(); end
if nargin < 2, outFile = ''; end
O = B_defaultOpts();
f = fieldnames(opts);
for i = 1:numel(f), O.(f{i}) = opts.(f{i}); end
pal = O.pal; S = B_styleSettings();

W = 14; H = 8.2;                                  % canvas in data units
if nargin < 3 || isempty(fig)
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 17.7/2.54 17.7/2.54*H/W], ...
                 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');
    pos = [0 0 1 1];
end
ax = axes('Parent', fig, 'Position', pos);
hold(ax, 'on'); axis(ax, 'off');
set(ax, 'XLim', [0 W], 'YLim', [O.yLo H]);

text(0.10, 7.85, O.panel, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fsLetter, ...
     'FontWeight', 'bold', 'Color', pal.text, 'VerticalAlignment', 'middle');
text(0.45, 7.85, 'Training and pattern-retrieval protocol', 'Parent', ax, ...
     'FontName', S.font, 'FontSize', S.fsTitle, 'FontWeight', 'bold', 'Color', pal.text, ...
     'VerticalAlignment', 'middle');

colX  = [0.30 4.40; 4.95 9.05; 9.60 13.70];       % [left right] per phase
phCol = {pal.pc, pal.bc, pal.mfa};       % step colors = panel A population colors
names = {'Resting state', 'Training', 'Retrieval testing'};

for k = 1:3
    cx = mean(colX(k,:));
    B_drawChip(ax, cx, 6.98, diff(colX(k,:)), 0.56, k, names{k}, phCol{k}, pal, S);
end
for k = 1:2
    xa = colX(k,2) + 0.07; xb = colX(k+1,1) - 0.07;
    B_arrowLine(ax, [xa 6.98], [xb 6.98], pal.subtext, 1.8, 0.14, 0.07);
end

yb = 5.70; hp = 0.48;                              % baseline, pulse height
x1 = colX(1,1) + 0.45; x2 = colX(1,2) - 0.45;
line([x1 x2], [yb yb], 'Parent', ax, 'Color', pal.rest, 'LineWidth', 1.6);
text(mean([x1 x2]), yb + 0.24, 'background noise only', 'Parent', ax, 'FontName', S.font, ...
     'FontSize', S.fs, 'FontAngle', 'italic', 'Color', pal.subtext, 'HorizontalAlignment', 'center');
B_dimLine(ax, x1, x2, yb - 0.26, sprintf('%s ms', B_commaNum(O.restMs)), pal, S);

x1 = colX(2,1) + 0.40; x2 = colX(2,2) - 0.40;
pw = 0.30; px = x1 + [0.30 1.15 2.00 3.00];
line([x1 x2], [yb yb], 'Parent', ax, 'Color', pal.text, 'LineWidth', 1.4);
tags = {'P1', 'P2', 'P3', 'P3'};
for i = 1:numel(px)
    B_pulse(ax, px(i), pw, yb, hp, pal.cue);     % all cells of the assembly
    text(px(i) + pw/2, yb + hp + 0.14, tags{i}, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, ...
         'FontWeight', 'bold', 'Color', shade(pal.cue, 0.2), 'HorizontalAlignment', 'center');
end
B_dots3(ax, mean(px(3:4)) + pw/2, yb + hp/2, pal.subtext);
B_dimLine(ax, px(1), px(1) + pw, yb - 0.26, sprintf('%d ms', O.pulseMs), pal, S);
B_dimLine(ax, px(2) + pw, px(3), yb - 0.26, sprintf('ISI %d ms', O.isiMs), pal, S);
text(mean([x1 x2]), yb - 0.70, sprintf('all cells, %d presentations each', O.nTrain), 'Parent', ax, ...
     'FontName', S.font, 'FontSize', S.fs, 'Color', pal.subtext, 'HorizontalAlignment', 'center');

x1 = colX(3,1) + 0.40; x2 = colX(3,2) - 0.40;
pr = x1 + [0.30 1.15 2.00];
line([x1 x2], [yb yb], 'Parent', ax, 'Color', pal.text, 'LineWidth', 1.4);
for i = 1:numel(pr)
    B_halfPulse(ax, pr(i), pw, yb, hp, O.cuePct / 100, pal);
    text(pr(i) + pw/2, yb + hp + 0.14, sprintf('P%d', i), 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, ...
         'FontWeight', 'bold', 'Color', shade(pal.cue, 0.2), 'HorizontalAlignment', 'center');
end
B_dblArrow(ax, pr(1) + pw + 0.10, yb + hp * O.cuePct / 100, yb + hp, pal.retr);
B_dimLine(ax, pr(1), pr(1) + pw, yb - 0.26, sprintf('%d ms', O.cueMs), pal, S);
B_dimLine(ax, pr(2) + pw, pr(3), yb - 0.26, sprintf('ISI %d ms', O.isiMs), pal, S);
text(mean([x1 x2]), yb - 0.70, sprintf('first %d%% of the cells, one presentation each', O.cuePct), 'Parent', ax, ...
     'FontName', S.font, 'FontSize', S.fs, 'Color', pal.subtext, 'HorizontalAlignment', 'center');

if O.showRasters
yc0 = 0.80; yc1 = 4.78; hh = 0.92;                 % card bottom/top, header height
heads = {'(i) Spontaneous activity', '(ii) Full-pattern stimulation', '(iii) Partial-cue retrieval'};
subs  = {'Network at rest', ...
         'All cells of A1 to A3 stimulated', ...
         sprintf('Input: first %d%% of A1 to A3', O.cuePct)};
for k = 1:3
    B_drawCard(ax, colX(k,:), yc0, yc1, hh, heads{k}, subs{k}, pal, S);
end

if isempty(O.fullSpikes) && ~isempty(O.runFolder)
    [O.fullSpikes, O] = B_loadRunFolder(O.runFolder, O);
end
if ~isempty(O.fullSpikes)    && ~isstruct(O.fullSpikes)
    O.fullSpikes    = loadCA3Spikes(O.fullSpikes);
end
if isempty(O.fullSpikes),    O.fullSpikes    = B_illustrativeRun(O, 'full');    end

yR0 = 1.38; yR1 = 3.70;
B_drawRaster(fig, ax, pos, [colX(1,1)+0.78 yR0 colX(1,2)-0.22 yR1], O.fullSpikes, ...
           O.restWin, 'rest', O, pal, S, W, H);
B_drawRaster(fig, ax, pos, [colX(2,1)+0.78 yR0 colX(2,2)-0.22 yR1], O.fullSpikes, ...
           O.cueWin, 'full', O, pal, S, W, H);
B_drawRaster(fig, ax, pos, [colX(3,1)+0.78 yR0 colX(3,2)-0.22 yR1], [], ...
           O.cueWin, 'partial', O, pal, S, W, H);

yl = 0.35;
xL = [0.55 2.10 4.55 7.20 8.35 10.60];
B_legDot(ax, xL(1), yl, pal.rest);  B_legText(ax, xL(1) + 0.18, yl, 'Other PCs', pal, S);
B_legDot(ax, xL(2), yl, pal.cue);   B_legText(ax, xL(2) + 0.18, yl, 'Cued assembly neurons', pal, S);
patch('XData', xL(3) + [-0.10 0.10 0.10 -0.10], 'YData', yl + [-0.12 -0.12 0.12 0.12], ...
      'FaceColor', tint(pal.retr, 0.88), 'EdgeColor', pal.retr, 'LineWidth', 1.1, ...
      'LineStyle', '--', 'Parent', ax);
B_legText(ax, xL(3) + 0.18, yl, 'Uncued (to be retrieved)', pal, S);
B_legDot(ax, xL(4), yl, pal.bc);    B_legText(ax, xL(4) + 0.18, yl, 'Basket', pal, S);
B_legDot(ax, xL(5), yl, pal.mfa);   B_legText(ax, xL(5) + 0.18, yl, 'MFA ORDEN', pal, S);
patch('XData', xL(6) + [-0.10 0.10 0.10 -0.10], 'YData', yl + [-0.12 -0.12 0.12 0.12], ...
      'FaceColor', pal.cueShade, 'EdgeColor', 'none', 'Parent', ax);
B_legText(ax, xL(6) + 0.18, yl, 'Cue window', pal, S);

end
if ~isempty(outFile), exportFigure(fig, outFile); end
end

function O = B_defaultOpts()
O.panel      = 'B';
O.yLo        = 0;        % lowest canvas row drawn (4.65 = no raster cards)
O.showRasters = false;   % true = the cards (i)-(iii) with rasters below the traces
O.restMs     = 1000;     % resting-state duration
O.pulseMs    = 20;       % training pulse width
O.isiMs      = 210;      % gap between pulses (offset to next onset)
O.cueMs      = 20;       % retrieval cue duration
O.cuePct     = 50;       % fraction of each assembly cued at retrieval
O.nAssembly  = 20;       % neurons per assembly
O.nTrain     = 50;       % presentations of each pattern in training

O.fullSpikes = [];                  % struct t (ms), id, or a file; empty = placeholder
O.runFolder  = '';                  % paper run folder (spikes_*_full.txt, config.txt); sets the IDs
O.assemblies = {0:19, 20:39, 40:59};
O.cueOnsets  = [1010 1240 1470];    % ms, one per assembly
O.fullCueMs  = 20;                  % cue length in the fully cued run
O.retrWin    = 40;                  % ms after onset counted as retrieval
O.restWin    = [500 1000];          % card 1 window
O.cueWin     = [950 1550];          % cards 2 and 3 window
O.idPC  = [0 161];
O.idBC  = [162 171];
O.idMFA = [172 197];
O.pal = B_defaultPalette();
end

function pal = B_defaultPalette()
pal.cue     = hex2rgb('#2166CC');   % cued neurons, external input
pal.retr    = hex2rgb('#8C2BBF');   % uncued targets, retrieval phase
pal.rest    = hex2rgb('#737373');   % resting phase, other PCs
pal.pc      = hex2rgb('#2166CC');   % pyramidal cells (panel A)
pal.bc      = hex2rgb('#D92626');   % basket raster
pal.mfa     = hex2rgb('#1A8C33');   % MFA-ORDEN raster
pal.text    = hex2rgb('#212121');
pal.subtext = hex2rgb('#737373');
pal.rule    = hex2rgb('#D1D1D1');
pal.frame   = hex2rgb('#D1D1D1');   % panel borders (results figure)
pal.card    = hex2rgb('#FFFFFF');
pal.cardEdge = hex2rgb('#D1D1D1');
pal.cueShade = hex2rgb('#CCE3F7');   % cue shading (results figure)
end

function S = B_styleSettings()
S.font = 'Times New Roman';     % same serif as the results figure
S.fs = 8; S.fsTitle = 9; S.fsLetter = 11;   % printed sizes (pt)
end

function B_drawChip(ax, cx, cy, w, h, num, label, col, pal, S)
rectangle('Position', [cx-w/2 cy-h/2 w h], 'Curvature', [0 0], ...
          'FaceColor', tint(col, 0.92), 'EdgeColor', col, 'LineWidth', 1.3, 'Parent', ax);
patch('XData', cx-w/2 + [0 h h 0], 'YData', cy + h/2*[-1 -1 1 1], ...
      'FaceColor', col, 'EdgeColor', col, 'LineWidth', 1.3, 'Parent', ax);
text(cx-w/2 + h/2, cy, sprintf('%d', num), 'Parent', ax, 'FontName', S.font, ...
     'FontSize', S.fsTitle, 'FontWeight', 'bold', 'Color', 'w', ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
text(cx-w/2 + h + 0.20, cy, label, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fsTitle, ...
     'FontWeight', 'bold', 'Color', shade(col, 0.15), 'VerticalAlignment', 'middle');
end

function B_drawCard(ax, xr, y0, y1, hh, head, sub, pal, S) %#ok<INUSL>
rectangle('Position', [xr(1) y0 diff(xr) y1-y0], 'Curvature', [0 0], ...
          'FaceColor', pal.card, 'EdgeColor', pal.cardEdge, 'LineWidth', 1.0, 'Parent', ax);
text(xr(1)+0.18, y1-0.28, head, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fsTitle, ...
     'FontWeight', 'bold', 'Color', pal.text, 'VerticalAlignment', 'middle');
text(xr(1)+0.18, y1-0.62, sub, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, ...
     'Color', pal.subtext, 'VerticalAlignment', 'middle');
end

function B_drawRaster(fig, ax, ppos, box, sp, win, mode, O, pal, S, W, H)
rpos = [ppos(1) + ppos(3)*box(1)/W, ppos(2) + ppos(4)*box(2)/H, ...
        ppos(3)*(box(3)-box(1))/W,  ppos(4)*(box(4)-box(2))/H];
rx = axes('Parent', fig, 'Position', rpos, 'Color', 'none'); hold(rx, 'on');
yl = [min([O.idPC O.idBC O.idMFA]) - 1, max([O.idPC O.idBC O.idMFA]) + 1];

if ~strcmp(mode, 'rest')
    cl = O.fullCueMs; if strcmp(mode, 'partial'), cl = O.cueMs; end
    for k = 1:numel(O.cueOnsets)
        c = O.cueOnsets(k);
        patch('XData', [c c+cl c+cl c], 'YData', yl([1 1 2 2]), ...
              'FaceColor', pal.cueShade, 'EdgeColor', 'none', 'Parent', rx);
    end
end

if strcmp(mode, 'partial')                % input only: cue blocks, no spikes
    B_drawPartialInput(rx, O, pal);
    sp = struct('t', [], 'id', []);
end
t = sp.t(:); id = sp.id(:);
m = t >= win(1) & t <= win(2);
t = t(m); id = id(m);
g = B_classifySpikes(t, id, mode, O);
cols = {pal.rest, pal.bc, pal.mfa, pal.cue, pal.retr};
msz  = [3 4 4 5 5];
for k = [1 2 3 4 5]                      % highlighted spikes drawn last
    q = g == k;
    if any(q)
        plot(rx, t(q), id(q), '.', 'Color', cols{k}, 'MarkerSize', msz(k));
    end
end

if ~strcmp(mode, 'rest')
    for k = 1:numel(O.assemblies)
        a = O.assemblies{k};
        x = O.cueOnsets(k) + 0.045 * diff(win);
        if x < win(2)
            text(x, mean(a([1 end])), sprintf('P%d', k), 'Parent', rx, ...
                 'FontName', S.font, 'FontSize', S.fs, 'FontWeight', 'bold', ...
                 'Color', shade(pal.cue, 0.2), 'VerticalAlignment', 'middle');
        end
    end
end

set(rx, 'XLim', win, 'YLim', yl, 'Box', 'off', 'TickDir', 'out', 'Layer', 'top', ...
    'FontName', S.font, 'FontSize', S.fs, 'XColor', pal.text, 'YColor', pal.text, ...
    'LineWidth', 0.8, 'XTick', linspace(win(1), win(2), 3), ...
    'YTick', [0 O.idPC(2) + 1]);
xlabel(rx, 'Time (ms)', 'FontName', S.font, 'FontSize', S.fs, 'Color', pal.text);
ylabel(rx, 'Neuron ID', 'FontName', S.font, 'FontSize', S.fs, 'Color', pal.text);
set(fig, 'CurrentAxes', ax);
end

function B_drawPartialInput(rx, O, pal)
for k = 1:numel(O.assemblies)
    a = O.assemblies{k}; c = O.cueOnsets(k); cl = O.cueMs;
    nC = round(numel(a) * O.cuePct / 100);
    cued = a(1:nC); unc = a(nC+1:end);
    patch('XData', [c c+cl c+cl c], 'YData', [cued(1)-0.5 cued(1)-0.5 cued(end)+0.5 cued(end)+0.5], ...
          'FaceColor', pal.cue, 'EdgeColor', pal.cue, 'Parent', rx);
    if ~isempty(unc)
        patch('XData', [c c+cl c+cl c], 'YData', [unc(1)-0.5 unc(1)-0.5 unc(end)+0.5 unc(end)+0.5], ...
              'FaceColor', tint(pal.retr, 0.88), 'EdgeColor', pal.retr, ...
              'LineStyle', '--', 'LineWidth', 1.0, 'Parent', rx);
    end
end
end

function g = B_classifySpikes(t, id, mode, O)
g = ones(size(id));
g(id >= O.idBC(1)  & id <= O.idBC(2))  = 2;
g(id >= O.idMFA(1) & id <= O.idMFA(2)) = 3;
if strcmp(mode, 'rest'), return; end
for k = 1:numel(O.assemblies)
    a = O.assemblies{k}; c = O.cueOnsets(k);
    if strcmp(mode, 'full')
        cued = a; cl = O.fullCueMs; uncued = [];
    else
        nC = round(numel(a) * O.cuePct / 100);
        cued = a(1:nC); uncued = a(nC+1:end); cl = O.cueMs;
    end
    inCue = t >= c & t <= c + cl + 2;
    g(inCue & ismember(id, cued)) = 4;
    if ~isempty(uncued)
        inRet = t >= c & t <= c + O.retrWin;
        g(inRet & ismember(id, uncued)) = 5;
    end
end
end

function sp = B_illustrativeRun(O, mode)
B_urand(11 + strcmp(mode, 'partial'));
T0 = 400; T1 = 1600; t = []; id = [];
f = 16;                                              % population rhythm
for n = O.idPC(1):O.idPC(2)                          % PCs: rhythmic, sparse
    k  = B_poissLocal(22 * (T1 - T0) / 1000);
    tc = T0 + (T1 - T0) * B_urand(k);
    ph = 2*pi*f*tc/1000 + 2*pi*n/300;
    tc = tc(B_urand(k) < 0.20 * (1 + cos(ph)));
    t = [t; tc]; id = [id; n*ones(numel(tc),1)]; %#ok<AGROW>
end
for n = O.idMFA(1):O.idMFA(2)                        % MFA: ~16 Hz, jittered
    tc = (T0 + mod(n,3)*7 : 1000/f : T1)';
    tc = tc + 5*(B_urand(numel(tc)) - 0.5);
    tc = tc(B_urand(numel(tc)) < 0.6);
    t = [t; tc]; id = [id; n*ones(numel(tc),1)]; %#ok<AGROW>
end
for n = O.idBC(1):O.idBC(2)                          % basket: fast, regular
    tc = (T0 + mod(n,4)*4 : 25 : T1)';
    tc = tc(B_urand(numel(tc)) < 0.55);
    t = [t; tc]; id = [id; n*ones(numel(tc),1)]; %#ok<AGROW>
end
for k = 1:numel(O.assemblies)                        % cue responses
    a = O.assemblies{k}; c = O.cueOnsets(k);
    if strcmp(mode, 'full')
        cued = a; uncued = []; cl = O.fullCueMs;
    else
        nC = round(numel(a) * O.cuePct / 100);
        cued = a(1:nC); uncued = a(nC+1:end); cl = O.cueMs;
    end
    for n = cued
        tc = (c + 1 : 3 : c + cl)';
        t = [t; tc]; id = [id; n*ones(numel(tc),1)]; %#ok<AGROW>
    end
    for n = uncued
        tc = c + 6 + 18*B_urand(2);
        t = [t; tc]; id = [id; n*ones(numel(tc),1)]; %#ok<AGROW>
    end
    for n = O.idMFA(1):O.idBC(2)                     % interneuron volley
        tc = c + 4 + 14*B_urand(3);
        t = [t; tc]; id = [id; n*ones(numel(tc),1)]; %#ok<AGROW>
    end
end
sp.t = t; sp.id = id;
end

function u = B_urand(n)
persistent x
if isempty(x), x = 1; end
if nargout == 0, x = n; return; end
u = zeros(n, 1);
for i = 1:n
    x = mod(1664525 * x + 1013904223, 4294967296);
    u(i) = (x + 0.5) / 4294967296;
end
end

function k = B_poissLocal(lam)
L = exp(-lam); k = 0; p = 1;
while true
    p = p * B_urand(1); if p < L, break; end
    k = k + 1;
end
end

function B_pulse(ax, x, w, yb, h, col)
patch('XData', [x x x+w x+w], 'YData', [yb yb+h yb+h yb], 'FaceColor', tint(col, 0.75), ...
      'EdgeColor', 'none', 'Parent', ax);
line([x x x+w x+w], [yb yb+h yb+h yb], 'Parent', ax, 'Color', col, 'LineWidth', 1.6);
end

function B_assemblyCards(ax, colX, O, pal, S)
y0 = 2.62; y1 = 4.55;
heads = {'(i) Rest', '(ii) Training', '(iii) Retrieval'};
subs  = {'background noise only', 'all cells of one assembly stimulated', ...
         sprintf('%d%% of the assembly cued, rest recalled', O.cuePct)};
grey = hex2rgb('#B4B2A9');
nCol = 12; nRow = 5; rows = y1 - 0.80 - (0:nRow - 1) * 0.215;
asm = [3 17 22 30 41 9 26 35 48 58];
nc = round(numel(asm) * O.cuePct / 100);
for k = 1:3
    xr = colX(k, :);
    rectangle('Position', [xr(1) y0 diff(xr) y1 - y0], 'Curvature', [0 0], 'FaceColor', pal.card, ...
              'EdgeColor', pal.cardEdge, 'LineWidth', 0.8, 'Parent', ax);
    text(xr(1) + 0.15, y1 - 0.22, heads{k}, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fsTitle, ...
         'FontWeight', 'bold', 'Color', pal.text, 'VerticalAlignment', 'middle');
    text(xr(1) + 0.15, y1 - 0.50, subs{k}, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, ...
         'Color', pal.subtext, 'VerticalAlignment', 'middle');
    xs = xr(1) + 0.40 + (0:nCol - 1) * 0.30;
    c = repmat(grey, nCol * nRow, 1);
    if k == 2, c(asm, :) = repmat(pal.cue, numel(asm), 1); end
    if k == 3
        c(asm(1:nc), :) = repmat(pal.cue, nc, 1);
        c(asm(nc + 1:end), :) = repmat(pal.retr, numel(asm) - nc, 1);
    end
    for r = 1:nRow
        for i = 1:nCol
            q = (r - 1) * nCol + i;
            plot(ax, xs(i), rows(r), 'o', 'MarkerSize', 5, 'MarkerFaceColor', c(q, :), 'MarkerEdgeColor', 'none');
        end
    end
end
yk = 2.32; xk = [colX(1, 1) + 0.15, 4.0, 8.2];
lab = {'stimulated', 'recalled (not stimulated)', 'other pyramidal cells'};
cols = {pal.cue, pal.retr, grey};
for i = 1:3
    plot(ax, xk(i), yk, 'o', 'MarkerSize', 5, 'MarkerFaceColor', cols{i}, 'MarkerEdgeColor', 'none');
    text(xk(i) + 0.18, yk, lab{i}, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, ...
         'Color', pal.text, 'VerticalAlignment', 'middle');
end
end

function B_halfPulse(ax, x, w, yb, h, frac, pal)
hc = h * frac;
patch('XData', [x x x+w x+w], 'YData', [yb yb+hc yb+hc yb], 'FaceColor', tint(pal.cue, 0.75), ...
      'EdgeColor', 'none', 'Parent', ax);
line([x x x+w x+w], [yb yb+hc yb+hc yb], 'Parent', ax, 'Color', pal.cue, 'LineWidth', 1.6);
patch('XData', [x x x+w x+w], 'YData', [yb+hc yb+h yb+h yb+hc], 'FaceColor', tint(pal.retr, 0.88), ...
      'EdgeColor', pal.retr, 'LineStyle', '--', 'LineWidth', 1.0, 'Parent', ax);
end

function [sp, O] = B_loadRunFolder(folder, O)
cfg = fileread(fullfile(folder, 'config.txt'));
names = {}; n = [];
for g = 0:9
    tn = regexp(cfg, sprintf('group_name_%d\\s+(\\S+)', g), 'tokens', 'once');
    tk = regexp(cfg, sprintf('(?m)^n_%d\\s+(\\d+)', g), 'tokens', 'once');
    if isempty(tn) || isempty(tk), break; end
    names{end+1} = tn{1}; n(end+1) = str2double(tk{1}); %#ok<AGROW>
end
if isempty(names), error('B_loadRunFolder: no group_name_/n_ lines in %s', fullfile(folder, 'config.txt')); end
first = [0 cumsum(n(1:end-1))];
t = []; id = [];
for g = 1:numel(names)
    f = fullfile(folder, sprintf('spikes_%s_full.txt', names{g}));
    if exist(f, 'file') ~= 2, error('B_loadRunFolder: %s not found', f); end
    M = dlmread(f);
    if isempty(M), continue; end
    id = [id; M(:,1) + first(g)]; t = [t; M(:,2)]; %#ok<AGROW>
    rng = first(g) + [0 n(g) - 1];
    switch lower(names{g})
        case 'pyramidal', O.idPC = rng;
        case 'basket',    O.idBC = rng;
        otherwise,        if ~isempty(strfind(lower(names{g}), 'mfa')), O.idMFA = rng; end
    end
end
a = regexp(cfg, '(?m)^assembly_size\s+(\d+)', 'tokens', 'once');
if ~isempty(a)
    A = str2double(a{1}); O.nAssembly = A;
    O.assemblies = {0:A-1, A:2*A-1, 2*A:3*A-1};
end
sp.t = t; sp.id = id;
fprintf('Run folder: %d spikes; PC %d-%d, basket %d-%d, MFA ORDEN %d-%d\n', numel(t), O.idPC, O.idBC, O.idMFA);
end

function B_dots3(ax, x, y, col)
for i = -1:1
    B_fillCircle(ax, [x + i*0.11, y], 0.028, col, 'none', 1);
end
end

function B_dimLine(ax, x1, x2, y, label, pal, S)
tk = 0.07;
line([x1 x2], [y y], 'Parent', ax, 'Color', pal.subtext, 'LineWidth', 0.9);
line([x1 x1], y + [-tk tk], 'Parent', ax, 'Color', pal.subtext, 'LineWidth', 0.9);
line([x2 x2], y + [-tk tk], 'Parent', ax, 'Color', pal.subtext, 'LineWidth', 0.9);
text(mean([x1 x2]), y - 0.20, label, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, ...
     'Color', pal.text, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end

function B_arrowLine(ax, a, b, col, lw, hl, hw, ls)
if nargin < 8, ls = '-'; end
d = (b - a) / norm(b - a);
line([a(1) b(1)-d(1)*hl*0.8], [a(2) b(2)-d(2)*hl*0.8], 'Parent', ax, 'Color', col, ...
     'LineWidth', lw, 'LineStyle', ls);
B_tri(ax, b, d, hl, hw, col, col, 1);
end

function B_dblArrow(ax, x, y1, y2, col)
hl = min(0.07, 0.35 * (y2 - y1)); hw = 0.04;
line([x x], [y1 + hl * 0.8, y2 - hl * 0.8], 'Parent', ax, 'Color', col, 'LineWidth', 1.0);
B_tri(ax, [x y2], [0 1], hl, hw, col, col, 0.5);
B_tri(ax, [x y1], [0 -1], hl, hw, col, col, 0.5);
end

function B_tri(ax, tip, d, h, w, fc, ec, lw)
n = [-d(2) d(1)]; b = tip - d*h;
V = [tip; b + n*w; b - n*w];
hp = patch('XData', V(:,1), 'YData', V(:,2), 'FaceColor', fc, 'EdgeColor', ec, ...
           'LineWidth', lw, 'Parent', ax);
if isprop(hp, 'LineJoin'), set(hp, 'LineJoin', 'miter'); end
end

function B_legDot(ax, x, y, col)
B_fillCircle(ax, [x y], 0.075, col, 'none', 1);
end

function h = B_fillCircle(ax, c, r, fc, ec, lw)
th = linspace(0, 2*pi, 80);
h = patch('XData', c(1) + r*cos(th), 'YData', c(2) + r*sin(th), ...
          'FaceColor', fc, 'EdgeColor', ec, 'LineWidth', lw, 'Parent', ax);
end

function B_legText(ax, x, y, str, pal, S)
text(x, y, str, 'Parent', ax, 'FontName', S.font, 'FontSize', S.fs, 'Color', pal.text, ...
     'VerticalAlignment', 'middle');
end

function s = B_commaNum(n)
s = sprintf('%d', n);
k = numel(s) - 3;
while k > 0, s = [s(1:k) ',' s(k+1:end)]; k = k - 3; end
end

function rgb = hex2rgb(hex)
hex = strrep(hex, '#', '');
rgb = [hex2dec(hex(1:2)) hex2dec(hex(3:4)) hex2dec(hex(5:6))] / 255;
end

function c = tint(c, f)    % mix toward white
c = c + (1 - c) * f;
end

function c = shade(c, f)   % mix toward black
c = c * (1 - f);
end

function exportFigure(fig, outFile)
[~, ~, ext] = fileparts(outFile);
isOctave = exist('OCTAVE_VERSION', 'builtin') ~= 0;
if ~isOctave && exist('exportgraphics', 'file')
    if any(strcmpi(ext, {'.pdf', '.eps', '.svg'}))
        exportgraphics(fig, outFile, 'ContentType', 'vector', 'BackgroundColor', 'white');
    else
        exportgraphics(fig, outFile, 'Resolution', 600, 'BackgroundColor', 'white');
    end
else
    switch lower(ext)
        case '.pdf', print(fig, outFile, '-dpdf', '-painters');
        case '.svg', print(fig, outFile, '-dsvg');
        case '.eps', print(fig, outFile, '-depsc');
        otherwise,   print(fig, outFile, '-dpng', '-r300');
    end
end
end

function sp = loadCA3Spikes(src, idBase)

if nargin < 2, idBase = 'auto'; end

if iscell(src)                                  % ---- CARLsim spike files
    t = []; id = [];
    for k = 1:size(src, 1)
        [tk, ik] = readCarlsim(src{k,1}, idBase);
        t  = [t;  tk(:)];                       %#ok<AGROW>
        id = [id; ik(:) + src{k,2}];            %#ok<AGROW>
    end
elseif ischar(src) || (exist('isstring', 'builtin') && isstring(src))
    src = char(src);
    [~, ~, ext] = fileparts(src);
    switch lower(ext)
        case '.mat'
            [t, id] = readMat(src);
        case '.dat'
            [t, id] = readCarlsim(src, idBase);  % single group, no offset
        otherwise                                % csv / txt / tsv
            [t, id] = readText(src);
    end
else
    error('loadCA3Spikes:input', 'Pass a file name or an {file, offset} cell array.');
end

[t, order] = sort(double(t(:)));
id = double(id(:)); id = id(order);
sp.t = t; sp.id = id;
fprintf('loadCA3Spikes: %d spikes, t = %.0f to %.0f ms, IDs %d to %d\n', ...
        numel(t), min(t), max(t), min(id), max(id));
end

function [t, id] = readCarlsim(file, idBase)
if ~exist('SpikeReader', 'file')
    error('loadCA3Spikes:SpikeReader', ...
         ['SpikeReader not found. Add CARLsim''s offline analysis toolbox:\n' ...
          '  addpath(''<CARLSIM_ROOT>/tools/offline_analysis_toolbox'')']);
end
SR  = SpikeReader(file);
aer = SR.readSpikes(-1);                         % [times; neuronIds]
t = aer(1,:); id = aer(2,:);
if ischar(idBase)                                % 'auto'
    nGrp = prod(SR.getGrid3D());
    if ~isempty(id) && min(id) >= 1 && max(id) == nGrp
        id = id - 1;                             % 1-based -> 0-based
    end
else
    id = id - idBase;
end
end

function [t, id] = readMat(file)
S = load(file);
f = fieldnames(S);
tNames  = {'t', 'time', 'times', 'spkTimes', 'spike_times', 'spikeTimes'};
idNames = {'id', 'ids', 'nid', 'neuron', 'neuronIDs', 'neuron_ids', 'spkIDs'};
if numel(f) == 1 && isstruct(S.(f{1}))           % one struct inside the file
    S = S.(f{1}); f = fieldnames(S);
end
it = find(ismember(f, tNames), 1); ii = find(ismember(f, idNames), 1);
if ~isempty(it) && ~isempty(ii)
    t = S.(f{it}); id = S.(f{ii});
    return
end
for k = 1:numel(f)                               % fall back to an Nx2 matrix
    v = S.(f{k});
    if isnumeric(v) && size(v, 2) == 2
        t = v(:,1); id = v(:,2); return
    end
end
error('loadCA3Spikes:mat', ...
      'No t/id variables or Nx2 matrix found in %s (variables: %s).', file, strjoin(f', ', '));
end

function [t, id] = readText(file)
fid = fopen(file, 'r');
if fid < 0, error('loadCA3Spikes:open', 'Cannot open %s.', file); end
C = textscan(fid, '%s', 'Delimiter', '\n');
fclose(fid);
lines = C{1};
M = zeros(numel(lines), 2); n = 0;
for k = 1:numel(lines)
    v = sscanf(strrep(strrep(lines{k}, ',', ' '), ';', ' '), '%f');
    if numel(v) >= 2                             % header / blank lines skipped
        n = n + 1; M(n,:) = v(1:2)';
    end
end
M = M(1:n, :);
t = M(:,1); id = M(:,2);
end
