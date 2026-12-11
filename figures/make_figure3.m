function make_figure3(opts)
%MAKE_FIGURE3 Figure 5: cost of recall in synaptic operations.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

d.networks = {'0.0001', 'results/ca3_bio_s1e-4'; '0.001', 'results/ca3_bio_s1e-3'; ...
              '0.01', 'results/ca3_bio_s1e-2'; 'Large scale', 'results/ca3_full'};
d.scales        = [];        % per network, only for fan-out source 3, e.g. [1e-4 1e-4 1e-4 1]
d.costWindowMs  = [0 30];    % ms after cue onset counted as the cost of one recall
d.traceWindow   = [-20 60];  % ms around cue onset for A
d.binMs         = 2;         % bin width in A
d.pJPerSynOp    = [];        % e.g. 23.6 to add an energy axis to C (pJ per SynOp of your platform)
d.frames        = false;     % true = grey box around each panel
d.recallVsCost  = false;     % true = D(i) reconstruction against cost (repeats Figure 2C, so off by default)
d.out           = 'figure3';
if nargin < 1, opts = struct(); end
f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(opts, f{k}), opts.(f{k}) = d.(f{k}); end
end

S.ink = [26 26 26]/255;  S.muted = [102 102 102]/255;  S.grid = [230 230 230]/255;
S.frame = [189 189 189]/255;  S.edge = [43 43 43]/255;
S.cue = hex2rgb('#dbe8f7');  S.font = 'Times New Roman';  S.frames = opts.frames;
S.cls.labels = {'pyramidal', 'basket', 'MFA ORDEN', 'other interneurons'};
S.cls.short  = {'PC', 'BC', 'MFA', 'Other'};   % MFA = MFA ORDEN; Other = types absent from the reduced model (caption)
S.cls.colors = [hex2rgb('#7a7a7a'); hex2rgb('#d1342f'); hex2rgb('#1f9e4a'); hex2rgb('#8c6d31')];

o2 = opts; o2.noFigure = true; o2.keepSpikes = true;
nets = make_figure2(o2);
nets = nets(cellfun(@(n) ~n.isRest, nets));
if isempty(nets), error('No network with cue presentations.'); end
labels = opts.networks(:, 1);
nN = numel(nets);
for k = 1:nN
    sc = NaN;
    if numel(opts.scales) == size(opts.networks, 1)
        kk = find(strcmp(labels, nets{k}.label) & strcmp(opts.networks(:, 2), nets{k}.folder), 1);
        if ~isempty(kk), sc = opts.scales(kk); end
    end
    nets{k} = cost_network(nets{k}, sc, opts);
    fprintf('%s: fan-out from %s; %.3g SynOps per cue (mean, %d-%d ms) = background %.3g + stimulus %.3g + recall %.3g\n', ...
            nets{k}.label, nets{k}.fanSource, mean(nets{k}.cost.total), opts.costWindowMs(1), opts.costWindowMs(2), ...
            mean(nets{k}.cost.background), mean(nets{k}.cost.stimulus), mean(nets{k}.cost.recall));
end

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 10.7 9.6], ...
             'PaperUnits', 'inches', 'PaperSize', [10.7 9.6], 'PaperPosition', [0 0 10.7 9.6], ...
             'InvertHardcopy', 'off');
ov = axes('Parent', fig, 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
hold(ov, 'on');
panel_frame(ov, [0.008 0.700 0.995 0.996], 'A', 'Synaptic operations around the recall cue', S);
panel_frame(ov, [0.008 0.405 0.995 0.692], 'B', 'Where the operations go', S);
panel_frame(ov, [0.008 0.004 0.420 0.362], 'C', 'Cost of one recall', S);
if opts.recallVsCost, dTitle = 'Cost, recall and network size'; else, dTitle = 'Cost against network size'; end
panel_frame(ov, [0.428 0.004 0.995 0.362], 'D', dTitle, S);

panel_a(fig, ov, [0.085 0.775 0.890 0.140], nets, opts, S);
panel_b(fig, ov, [0.090 0.428 0.880 0.172], nets, S);
panel_c(fig, [0.105 0.085 0.280 0.235], nets, opts, S);
if opts.recallVsCost
    panel_d(fig, ov, [0.500 0.085 0.200 0.255; 0.775 0.085 0.200 0.255], nets, opts, S);
else
    panel_d(fig, ov, [NaN NaN NaN NaN; 0.540 0.085 0.380 0.235], nets, opts, S);
end

if any(cellfun(@(n) has_marker(n.folder), nets))
    wm = axes('Parent', fig, 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
    text(wm, 0.5, 0.5, sprintf('SYNTHETIC PREVIEW DATA\nlayout only, not results'), 'Rotation', 28, ...
         'FontSize', 46, 'FontWeight', 'bold', 'Color', [0.97 0.86 0.86], 'HorizontalAlignment', 'center', ...
         'FontName', S.font);
end
paper_finalize(fig);   % 18 cm wide, printed type sizes (paper_style)
print(fig, [opts.out '.png'], '-dpng', '-r300');
print(fig, [opts.out '.pdf'], '-dpdf');
print(fig, [opts.out '.svg'], '-dsvg');
write_cost(opts.out, nets);
fprintf('Wrote %s.png/.pdf/.svg and %s_cost.csv\n', opts.out, opts.out);
end

function net = cost_network(net, scale, opts)
if net.isFullScale
    models = {full_scale_model(net.folder, net.label)};
    runOf = ones(1, numel(net.events));
else
    models = cell(1, numel(net.runs));
    for r = 1:numel(net.runs)
        models{r} = reduced_model(net.runs{r}, scale, net.label);
    end
    runOf = cellfun(@(e) e.run, net.events);
end
net.fanSource = models{1}.source;
tw = opts.traceWindow; cw = opts.costWindowMs; L = diff(cw);
edges = tw(1):opts.binMs:tw(2);
nE = numel(net.events);
trace = zeros(4, numel(edges) - 1, nE);
path = zeros(4, 4, nE);
total = zeros(1, nE); bg = zeros(1, nE); spikes = zeros(1, nE); stimC = zeros(1, nE);
for e = 1:nE
    M = models{runOf(e)}; on = net.events{e}.onset;
    for g = 1:numel(M.groups)
        G = M.groups(g);
        s = win(G.spk, on + tw(1), on + tw(2));
        if ~isempty(s)
            w = sum(G.deg(s(:, 1) + 1, :), 2);           % SynOps carried by each spike
            idx = floor((s(:, 2) - on - tw(1)) / opts.binMs) + 1;
            idx = min(max(idx, 1), numel(edges) - 1);
            trace(G.cls, :, e) = trace(G.cls, :, e) + accumarray(idx, w, [numel(edges) - 1 1])' / opts.binMs;
        end
        a = win(G.spk, on + cw(1), on + cw(2));
        if ~isempty(a)
            path(G.cls, :, e) = path(G.cls, :, e) + sum(G.deg(a(:, 1) + 1, :), 1);
            spikes(e) = spikes(e) + size(a, 1);
        end
        b = win(G.spk, on + cw(1) - L, on + cw(1));
        if ~isempty(b), bg(e) = bg(e) + sum(sum(G.deg(b(:, 1) + 1, :))); end
        if g == 1 && isfield(net.events{e}, 'cuedIds') && isfinite(net.stim)
            st = win(G.spk, on + cw(1), on + min(cw(2), net.stim + 1));
            if ~isempty(st)
                st = st(ismember(st(:, 1), net.events{e}.cuedIds), :);
                if ~isempty(st), stimC(e) = sum(sum(G.deg(st(:, 1) + 1, :))); end
            end
        end
    end
    total(e) = sum(sum(path(:, :, e)));
end
net.cost.edges = edges;
net.cost.trace = mean(trace, 3);                 % 4 classes x bins, SynOps per ms
net.cost.path = sum(path, 3) / max(sum(path(:)), eps) * 100;   % % of recall SynOps
net.cost.total = total; net.cost.background = bg; net.cost.spikes = spikes;
net.cost.stimulus = stimC;                       % SynOps of the cued PCs' driven spikes
net.cost.recall = total - bg - stimC;            % evoked SynOps that are not the stimulus itself
net.cost.hasClass = false(1, 4);
for m = 1:numel(models), net.cost.hasClass([models{m}.groups.cls]) = true; end
net.cost.totalSynapses = models{1}.totalSynapses;
end

function M = reduced_model(run, scale, label)
keys = {'pc', 'basket', 'mfa'};
N = [run.n.pc run.n.basket run.n.mfa];
deg = [];
src = '';
snap = snapshot_file(run.folder);
if ~isempty(snap) && (exist('SimulationReader', 'class') == 8 || exist('SimulationReader', 'file') == 2)
    try
        SR = SimulationReader(snap, true);
        gp = double(SR.syns.gGrpIdPre(:)); gq = double(SR.syns.gGrpIdPost(:)); ip = double(SR.syns.grpNIdPre(:));
        deg = cell(1, 3);
        for g = 1:3
            deg{g} = zeros(N(g), 3);
            for h = 1:3
                sel = gp == g - 1 & gq == h - 1;
                deg{g}(:, h) = accumarray(ip(sel) + 1, 1, [N(g) 1]);
            end
        end
        [~, nm, ext] = fileparts(snap); src = sprintf('saved network %s%s (real synapses)', nm, ext);
    catch err
        warning('CA3:Snapshot', '%s: could not read synapses from %s (%s); using probabilities.', label, snap, err.message);
        deg = [];
    end
end
if isempty(deg)
    P = NaN(3);
    for g = 1:3
        for h = 1:3
            kk = sprintf('p_%d%d', g - 1, h - 1);
            if isfield(run.cfg, kk), P(g, h) = str2double(run.cfg.(kk)); end
        end
    end
    if all(isfinite(P(:)))
        src = 'config connection probabilities (expected fan-out)';
    else
        if ~isfinite(scale)
            error(['%s: no saved network, no p_00..p_22 in the config, and no opts.scales for this network. ' ...
                   'Set opts.scales (e.g. 1e-4) so the full-scale probabilities can be scaled.'], label);
        end
        [Pf, Nf] = full_scale_table();
        sel = [1 3 7];                              % Pyramidal, Basket, MFA-ORDEN in the 8-type table
        syn = Pf(sel, sel) .* (Nf(sel)' * Nf(sel)) * scale;
        P = min(1, max(syn ./ (N' * N), 1 ./ (N' * N)));
        src = sprintf('full-scale probabilities scaled to %g (expected fan-out)', scale);
        warning('CA3:FanOut', '%s: config has no p_00..p_22; fan-out from %s.', label, src);
    end
    deg = cell(1, 3);
    for g = 1:3, deg{g} = repmat(P(g, :) .* N, N(g), 1); end
end
groups = struct('cls', {}, 'spk', {}, 'deg', {});
for g = 1:3
    D4 = zeros(N(g), 4); D4(:, 1:3) = deg{g};
    groups(g) = struct('cls', g, 'spk', run.spk.(keys{g}), 'deg', D4);
end
M.groups = groups; M.source = src;
M.totalSynapses = sum(cellfun(@(x) sum(x(:)), deg));
end

function M = full_scale_model(folder, label)
[~, Nt, names] = full_scale_table();
A = full_scale_synapses();
files = dir(fullfile(folder, 'spk_*.dat'));
key = {'pyramidal', 'axo', 'basket', 'cck', 'bistrat', 'ivy', 'mfa', 'quad'};
cls = [1 4 2 4 4 4 3 4];
idx = zeros(1, numel(files));
for k = 1:numel(files)
    nm = lower(files(k).name);
    for t = 1:8
        if ~isempty(strfind(nm, key{t}))
            if t == 3 && ~isempty(strfind(nm, 'cck')), continue; end
            idx(k) = t; break;
        end
    end
end
if any(idx == 0) || numel(unique(idx)) ~= 8
    error('%s: expected the 8 CA3 spike files (%s) in %s.', label, strjoin(names, ', '), folder);
end
N = zeros(1, 8); spk = cell(1, 8);
for k = 1:numel(files)
    [s, n] = read_carlsim_spk(fullfile(folder, files(k).name));
    u = unique(s, 'rows');
    if size(u, 1) < size(s, 1), s = u; end            % repeated (neuron, time) rows counted once (as Figure 2)
    [~, o] = sort(s(:, 2)); spk{idx(k)} = s(o, :); N(idx(k)) = n;
end
if ~isequal(N, Nt), error('%s: cell counts in %s do not match the large-scale network.', label, folder); end
groups = struct('cls', {}, 'spk', {}, 'deg', {});
for g = 1:8
    D4 = zeros(1, 4);
    for h = 1:8, D4(cls(h)) = D4(cls(h)) + A(g, h) / N(g); end
    groups(g) = struct('cls', cls(g), 'spk', spk{g}, 'deg', repmat(D4, N(g), 1));
end
M.groups = groups;
M.source = 'large-scale network as built, 8 cell types (mean fan-out per type)';
M.totalSynapses = sum(A(:));
end

function A = full_scale_synapses()
A = [
     142426276   1654747    171696    219407   2725529   2763843    888897   2630578
       2959339         0         0         0         0         0         0         0
        230500      4284        69        83      6607         0       322      1576
        336105      6313        90       126      9765         0       462     11035
       2356825     22299      2470      1639    169665     12764     11062     45842
       1495913      9095      2807      2678     56941      8002     13745      7708
        268634      3525       440       483      6144      2208       691      5478
      14226629     20319     20114     21747         0         0         0         0];
end

function [P, N, names] = full_scale_table()
names = {'Pyramidal', 'Axo-axonic', 'Basket', 'Basket CCK+', 'Bistratified', 'Ivy', 'MFA-ORDEN', 'QuadD-LM'};
N = [75377 1482 115 168 2281 1459 562 2609];
P = [0.0250664662232 0.0148205394733 0.0197417562763 0.0172994236281 0.0158570859248 0.0251567907914 0.0209934225689 0.0133672243607
     0.026533292649  0               0               0               0               0               0               0
     0.026533292649  0.025           0.005           0.005           0.025           0               0.005           0.005
     0.026533292649  0.025           0.005           0.005           0.025           0               0.005           0.025
     0.0137184476907 0.0065930729335 0.00926382440444 0.00431732093529 0.0325785208208 0.0038558097343 0.00862472688779 0.00775423637623
     0.0136019039234 0.00424634524061 0.0163006170687 0.0107422785406 0.0170315610012 0.00375271870053 0.0169285421706 0.00198176910684
     0.00634336585864 0.00437941786544 0.0072882240621 0.00526662735487 0.00480204193183 0.00267981747243 0.00210548528015 0.00375566003799
     0.0723352573933 0.00529496670795 0.0667209642727 0.04957246636  0               0               0               0];
end

function p = snapshot_file(folder)
p = '';
roots = {folder, fullfile(folder, 'dat_files')};
for r = 1:numel(roots)
    if exist(fullfile(roots{r}, 'network_final.dat'), 'file') == 2, p = fullfile(roots{r}, 'network_final.dat'); return; end
end
for r = 1:numel(roots)
    d = dir(fullfile(roots{r}, 'network_pres_*.dat'));
    if ~isempty(d)
        num = cellfun(@(s) str2double(regexprep(s, '\D', '')), {d.name});
        [~, i] = max(num); p = fullfile(roots{r}, d(i).name); return;
    end
end
end

function s = win(spk, t0, t1)
if isempty(spk), s = zeros(0, 2); return; end
s = spk(spk(:, 2) >= t0 & spk(:, 2) < t1, :);
end

function [spk, n] = read_carlsim_spk(file)
fid = fopen(file, 'r', 'ieee-le');
if fid < 0, error('Cannot open %s', file); end
c = onCleanup(@() fclose(fid));
if fread(fid, 1, 'int32') ~= 206661989, error('%s is not a CARLsim spike file.', file); end
ver = fread(fid, 1, 'float32'); n = NaN;
if ver >= 0.2 - 1e-6, n = prod(fread(fid, 3, 'int32')); end
x = fread(fid, [2 Inf], 'int32');
if isempty(x), spk = zeros(0, 2); else, spk = double([x(2, :)' x(1, :)']); end
end

function panel_a(fig, ov, rect, nets, opts, S)
x0 = rect(1); y0 = rect(2); w = rect(3); h = rect(4);
nN = numel(nets); gap = 0.045; sw = (w - gap * (nN - 1)) / nN;
for c = 1:nN
    net = nets{c}; e = net.cost.edges; ctr = (e(1:end-1) + e(2:end)) / 2;
    T = net.cost.trace / 1000;                      % thousands of SynOps per ms
    ax = axes('Parent', fig, 'Position', [x0 + (c - 1) * (sw + gap) y0 sw h]); hold(ax, 'on');
    ymax = max(sum(T, 1)) * 1.12; if ymax <= 0, ymax = 1; end
    patch(ax, [0 net.stim net.stim 0], [0 0 ymax ymax], S.cue, 'EdgeColor', 'none');
    base = zeros(size(ctr)); xs = [ctr(1) - diff(e(1:2)) / 2, ctr, ctr(end) + diff(e(1:2)) / 2];
    for k = 1:4
        if ~net.cost.hasClass(k), continue; end
        top = base + T(k, :);
        yt = [top(1) top top(end)]; yb = [base(1) base base(end)];
        fill(ax, [xs fliplr(xs)], [yt fliplr(yb)], S.cls.colors(k, :), 'EdgeColor', 'none', 'FaceAlpha', 0.85);
        base = top;
    end
    cw = opts.costWindowMs;
    line(ax, cw, ymax * 0.985 * [1 1], 'Color', S.ink, 'LineWidth', 0.7);
    line(ax, cw(1) * [1 1], ymax * [0.955 1.0], 'Color', S.ink, 'LineWidth', 0.7);
    line(ax, cw(2) * [1 1], ymax * [0.955 1.0], 'Color', S.ink, 'LineWidth', 0.7);
    text(ax, mean(cw), ymax * 1.0, 'cost window', 'FontSize', 6.5, 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontName', S.font, 'Color', S.ink);
    style_axes(ax, S);
    set(ax, 'XLim', e([1 end]), 'YLim', [0 ymax], 'XTick', e(1):20:e(end), 'Layer', 'top');
    try, ax.YAxis.Exponent = 0; catch, end
    grid_y(ax, S);
    xlabel(ax, 'Time after cue onset (ms)');
    if c == 1, ylabel(ax, 'SynOps per ms (thousands)'); end
    pos = get(ax, 'Position');
    text(ov, pos(1), pos(2) + pos(4) + 0.032, sprintf('%s (N = %s)', net.disp, fmt_thousands(net.totalNeurons)), ...
         'FontSize', 9, 'FontWeight', 'bold', 'FontName', S.font, 'Color', S.ink);
end
xl = 0.50; yk = 0.983;   % key in the title row: colour = sending population
text(ov, xl, yk, 'from:', 'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink);
xl = xl + 0.040;
step = [0.095 0.075 0.125 0.150];
for k = 1:4
    rectangle(ov, 'Position', [xl, yk - 0.005, 0.014, 0.010], 'FaceColor', S.cls.colors(k, :), 'EdgeColor', 'none');
    text(ov, xl + 0.019, yk, S.cls.labels{k}, 'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink);
    xl = xl + step(k);
end
end

function panel_b(fig, ov, rect, nets, S)
x0 = rect(1); y0 = rect(2); w = rect(3); h = rect(4);
nN = numel(nets); gap = 0.035; sw = (w - gap * (nN - 1)) / nN;
for c = 1:nN
    net = nets{c}; Pm = net.cost.path; has = net.cost.hasClass;
    ax = axes('Parent', fig, 'Position', [x0 + (c - 1) * (sw + gap) y0 sw h]); hold(ax, 'on');
    col = net.color; mx = max(Pm(:));
    for i = 1:4
        for j = 1:4
            if has(i) && has(j)
                a = 0.08 + 0.80 * sqrt(Pm(i, j) / max(mx, eps));
                fc = (1 - a) * [1 1 1] + a * col;
                lum = 0.299 * fc(1) + 0.587 * fc(2) + 0.114 * fc(3);
                if lum < 0.55, tc = [1 1 1]; else, tc = S.ink; end
                if Pm(i, j) >= 10, txt = sprintf('%.0f', Pm(i, j)); elseif Pm(i, j) >= 0.05, txt = sprintf('%.1f', Pm(i, j)); elseif Pm(i, j) > 0, txt = '<0.1'; else, txt = '0'; end
            else
                fc = [0.95 0.95 0.95]; tc = S.muted; txt = '-';
            end
            rectangle(ax, 'Position', [j - 0.5, i - 0.5, 1, 1], 'FaceColor', fc, 'EdgeColor', 'w', 'LineWidth', 1.2);
            text(ax, j, i, txt, 'HorizontalAlignment', 'center', 'FontSize', 7.5, 'FontName', S.font, 'Color', tc);
        end
    end
    set(ax, 'YDir', 'reverse', 'XLim', [0.5 4.5], 'YLim', [0.5 4.5], 'XTick', 1:4, 'YTick', 1:4, ...
        'XTickLabel', S.cls.short, 'YTickLabel', S.cls.short, 'TickLength', [0 0], 'FontName', S.font, ...
        'FontSize', 7.5, 'XColor', S.ink, 'YColor', S.ink, 'Box', 'off', 'Color', 'none', 'XAxisLocation', 'top');
    axis(ax, 'square');
    if c == 1
        xlabel(ax, 'to (postsynaptic)', 'FontSize', 7.5); ylabel(ax, 'from (presynaptic)', 'FontSize', 7.5);
    else
        set(ax, 'YTickLabel', {});
    end
    pos = get(ax, 'Position');
    text(ov, pos(1) + pos(3) / 2, pos(2) - 0.022, sprintf('%s (N = %s)', net.disp, fmt_thousands(net.totalNeurons)), ...
         'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold', 'FontName', S.font, 'Color', S.ink);
end
text(ov, x0 + w / 2, y0 - 0.050, 'Share of the SynOps in the cost window (%)', 'HorizontalAlignment', 'center', ...
     'FontSize', 8, 'FontName', S.font, 'Color', S.ink);
end

function panel_c(fig, rect, nets, opts, S)
ax = axes('Parent', fig, 'Position', rect); hold(ax, 'on');
nN = numel(nets);
comp = {'background', 'stimulus', 'recall'};
mk = {'s', '^', 'o'}; dx = [-0.22 0 0.22];
vmin = Inf; vmax = 0;
for j = 1:nN
    c = nets{j}.cost; col = nets{j}.color;
    if all(col == 0), light = [0.78 0.78 0.78]; else, light = 0.60 * [1 1 1] + 0.40 * col; end
    face = {light, col, [1 1 1]};
    tot = mean(c.total);
    line(ax, j + [-0.36 0.36], tot * [1 1], 'Color', S.ink, 'LineWidth', 1.4);
    vmax = max(vmax, tot);
    for q = 1:3
        v = c.(comp{q}); m = mean(v);
        if ~(m > 0)
            fprintf('%s: mean %s cost is %.3g SynOps (not positive); not drawn on the log axis.\n', nets{j}.label, comp{q}, m);
            continue;
        end
        pos = v(v > 0);
        if numel(pos) > 1
            line(ax, (j + dx(q)) * [1 1], [min(pos) max(pos)], 'Color', S.edge, 'LineWidth', 0.6);   % range over cues
        end
        plot(ax, j + dx(q), m, mk{q}, 'MarkerSize', 7, 'MarkerFaceColor', face{q}, 'MarkerEdgeColor', S.edge, 'LineWidth', 0.9);
        vmin = min([vmin, m, pos(:)']); vmax = max([vmax, m, pos(:)']);
    end
end
if ~isfinite(vmin), vmin = 1; end
ylo = 10 ^ floor(log10(max(vmin, 1)) - 0.3); yhi = 10 ^ (ceil(log10(max(vmax, 10)) + 0.15) + 0.5);
style_axes(ax, S);
set(ax, 'YScale', 'log', 'XLim', [0.4 nN + 0.6], 'YLim', [ylo yhi], 'XTick', 1:nN, ...
    'XTickLabel', cellfun(@(n) n.disp, nets, 'UniformOutput', false));
grid_y(ax, S);
lift = 10 ^ (0.030 * diff(log10([ylo yhi])));
for j = 1:nN
    tot = mean(nets{j}.cost.total);
    text(ax, j, tot * lift, [fmt_sig(tot) ' total'], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'FontSize', 7, 'FontName', S.font, 'Color', S.ink);
end
ylabel(ax, sprintf('SynOps per cue (%d-%d ms)', opts.costWindowMs(1), opts.costWindowMs(2)));
yl = get(ax, 'YLim');
keyTxt = {'background', 'stimulus', 'recall'};   % defined in the caption
keyFace = {[0.80 0.80 0.80], [0.40 0.40 0.40], [1 1 1]};
for q = 1:3   % key in the empty lower right, one decade per row above the bottom
    yk = 10 ^ (log10(yl(1)) + 0.30 + 0.50 * (3 - q));
    xk = nN - 0.95;
    plot(ax, xk, yk, mk{q}, 'MarkerSize', 5.5, 'MarkerFaceColor', keyFace{q}, 'MarkerEdgeColor', S.edge, 'LineWidth', 0.8);
    text(ax, xk + 0.15, yk, keyTxt{q}, 'FontSize', 7, 'FontName', S.font, 'Color', S.ink);
end
if ~isempty(opts.pJPerSynOp)
    ax2 = axes('Parent', fig, 'Position', rect, 'Color', 'none', 'YAxisLocation', 'right', 'XTick', [], ...
               'YScale', 'log', 'YLim', yl * opts.pJPerSynOp * 1e-6, 'XLim', get(ax, 'XLim'), ...
               'FontName', S.font, 'FontSize', 8, 'Box', 'off', 'XColor', 'none', 'YColor', S.ink);
    ylabel(ax2, sprintf('Energy per cue (\\muJ) at %g pJ/SynOp', opts.pJPerSynOp));
end
end

function panel_d(fig, ov, rects, nets, opts, S)
nN = numel(nets);
showRecall = all(isfinite(rects(1, :)));
if showRecall
ax = axes('Parent', fig, 'Position', rects(1, :)); hold(ax, 'on');
recLow = 0;
for j = 1:nN
    c = nets{j}.cost; rec = nets{j}.reconT;      % reconstruction (%), Methods definition (make_figure2)
    ok = isfinite(rec);
    scatter(ax, c.total(ok), rec(ok), 14, nets{j}.color, 'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none');
    plot(ax, mean(c.total), mean(rec(ok)), 'o', 'MarkerSize', 7, 'MarkerFaceColor', nets{j}.color, ...
         'MarkerEdgeColor', S.edge, 'LineWidth', 0.6);
    recLow = min([recLow rec(ok)]);
end
style_axes(ax, S); set(ax, 'XScale', 'log', 'YLim', [min(0, 10 * floor(recLow / 10)) 105]); grid_y(ax, S);
xl = get(ax, 'XLim'); set(ax, 'XLim', [xl(1) / 2, xl(2) * 2]);
xlabel(ax, 'SynOps per cue'); ylabel(ax, 'Reconstruction (%)');
pos = get(ax, 'Position');
text(ov, pos(1), pos(2) + pos(4) + 0.018, '(i) Recall vs cost', 'FontSize', 8.5, 'FontWeight', 'bold', ...
     'FontName', S.font, 'Color', S.ink);
legend_nets(ax, nets, S);
end
ax = axes('Parent', fig, 'Position', rects(2, :)); hold(ax, 'on');
Nn = cellfun(@(n) n.totalNeurons, nets); C = cellfun(@(n) mean(n.cost.total), nets);
for j = 1:nN
    c = nets{j}.cost.total;
    plot(ax, Nn(j) * [1 1], [min(c) max(c)], '-', 'Color', nets{j}.color, 'LineWidth', 1.2);
    plot(ax, Nn(j), C(j), 'o', 'MarkerSize', 7, 'MarkerFaceColor', nets{j}.color, 'MarkerEdgeColor', S.edge, 'LineWidth', 0.6);
end
style_axes(ax, S); set(ax, 'XScale', 'log', 'YScale', 'log'); grid_y(ax, S);
xr = [min(Nn) / 3, max(Nn) * 3]; set(ax, 'XLim', xr);
[~, i0] = min(Nn);
plot(ax, xr, C(i0) * (xr / Nn(i0)) .^ 1, ':', 'Color', S.muted, 'LineWidth', 0.9);
plot(ax, xr, C(i0) * (xr / Nn(i0)) .^ 2, '--', 'Color', S.muted, 'LineWidth', 0.7);
yl = [min(C) / 10, max(C) * 10]; set(ax, 'YLim', yl);
xg = Nn(i0) * 10 ^ 0.9;
text(ax, xg, C(i0) * (xg / Nn(i0)), '  slope 1', 'FontSize', 6.5, 'Color', S.ink, 'FontName', S.font, ...
     'VerticalAlignment', 'top', 'Clipping', 'on');
xg2 = Nn(i0) * 10 ^ 0.9;
text(ax, xg2, C(i0) * (xg2 / Nn(i0)) ^ 2, '  slope 2', 'FontSize', 6.5, 'Color', S.ink, 'FontName', S.font, ...
     'VerticalAlignment', 'bottom', 'Clipping', 'on');
ux = unique(Nn);
if numel(ux) >= 3     % two sizes always lie on a line; a slope needs at least three
    Cu = arrayfun(@(u) mean(C(Nn == u)), ux);
    k = polyfit(log10(ux), log10(Cu), 1);
    plot(ax, xr, 10 .^ polyval(k, log10(xr)), '-', 'Color', S.ink, 'LineWidth', 0.8);
    text(ax, xr(1) * 1.3, yl(2) / 1.6, sprintf('fitted slope: %.2f (%d network sizes)', k(1), numel(ux)), 'FontSize', 7, ...
         'FontName', S.font, 'Color', S.ink, 'VerticalAlignment', 'top');
else
    text(ax, xr(1) * 1.3, yl(2) / 1.6, sprintf('%d network size(s): no slope fitted', numel(ux)), 'FontSize', 7, ...
         'FontName', S.font, 'Color', S.muted, 'VerticalAlignment', 'top');
end
xlabel(ax, 'Neurons in network'); ylabel(ax, 'SynOps per cue');
pos = get(ax, 'Position');
if showRecall
    text(ov, pos(1), pos(2) + pos(4) + 0.018, '(ii) Cost vs network size', 'FontSize', 8.5, 'FontWeight', 'bold', ...
         'FontName', S.font, 'Color', S.ink);
else
    legend_nets(ax, nets, S, 0.66, 0.34);
end
end

function legend_nets(ax, nets, S, xf, yf)
if nargin < 4, xf = 0.06; end
if nargin < 5, yf = 0.28; end
yl = get(ax, 'YLim'); xl = get(ax, 'XLim');
logY = strcmp(get(ax, 'YScale'), 'log');
for j = 1:numel(nets)
    f = yf - 0.085 * (j - 1);
    if logY, y = 10 ^ (log10(yl(1)) + f * diff(log10(yl))); else, y = yl(1) + f * diff(yl); end
    x = 10 ^ (log10(xl(1)) + xf * diff(log10(xl)));
    plot(ax, x, y, 'o', 'MarkerSize', 5, 'MarkerFaceColor', nets{j}.color, 'MarkerEdgeColor', S.edge, 'LineWidth', 0.5);
    text(ax, x * 1.35, y, nets{j}.disp, 'FontSize', 7, 'FontName', S.font, 'Color', S.ink);
end
set(ax, 'YLim', yl, 'XLim', xl);
end

function write_cost(out, nets)
fid = fopen([out '_cost.csv'], 'w');
fprintf(fid, ['network,neurons,fan_out_source,repetition,pattern,onset_ms,spikes,synops,synops_background,' ...
              'synops_stimulus,synops_recall,reconstruction_pct,pcc\n']);
for k = 1:numel(nets)
    n = nets{k};
    for e = 1:numel(n.events)
        ev = n.events{e}; c = n.cost;
        fprintf(fid, '%s,%d,"%s",%d,%d,%g,%d,%.6g,%.6g,%.6g,%.6g,%.3f,%.4f\n', n.label, n.totalNeurons, n.fanSource, ...
                ev.repetition, ev.pattern + 1, ev.onset, c.spikes(e), c.total(e), c.background(e), ...
                c.stimulus(e), c.recall(e), ev.reconT, ev.pcc);
    end
end
fclose(fid);
end

function s = fmt_sig(x)
if x >= 1e6, s = sprintf('%.3g M', x / 1e6);
elseif x >= 1e3, s = sprintf('%.3g k', x / 1e3);
else, s = sprintf('%.3g', x); end
end

function tf = has_marker(folder)
tf = false; d = folder;
for k = 1:6
    if exist(fullfile(d, 'SYNTHETIC_PREVIEW_DATA'), 'file') == 2, tf = true; return; end
    p = fileparts(d); if strcmp(p, d), return; end, d = p;
end
end

function rgb = hex2rgb(h)
h = strrep(h, '#', '');
rgb = [hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))] / 255;
end

function s = fmt_thousands(x)
s = sprintf('%d', round(x));
n = numel(s);
for k = n - 3:-3:1, s = [s(1:k) ',' s(k + 1:end)]; end
end

function style_axes(ax, S)
set(ax, 'FontName', S.font, 'FontSize', 8, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 0.7, ...
    'XColor', [0.2 0.2 0.2], 'YColor', [0.2 0.2 0.2], 'Color', 'none');
end

function grid_y(ax, S)
set(ax, 'YGrid', 'on', 'GridColor', S.grid, 'GridAlpha', 1);
end

function panel_frame(ov, r, letter, ttl, S)
if S.frames, rectangle(ov, 'Position', [r(1) r(2) r(3) - r(1) r(4) - r(2)], 'EdgeColor', S.frame, 'LineWidth', 0.8); end
text(ov, r(1) + 0.009, r(4) - 0.007, letter, 'FontSize', 15, 'FontWeight', 'bold', 'VerticalAlignment', 'top', ...
     'FontName', S.font, 'Color', S.ink);
text(ov, r(1) + 0.033, r(4) - 0.010, ttl, 'FontSize', 11, 'FontWeight', 'bold', 'VerticalAlignment', 'top', ...
     'FontName', S.font, 'Color', S.ink);
end
