function make_figure_rasters(opts)
%MAKE_FIGURE_RASTERS Figure 2A-C: activity in the three phases of one run.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
d.runFolder = ''; d.parent = []; d.letter = 'A'; d.title = ''; d.scaleKey = ''; d.showKey = true; d.restWin = [500 1000]; d.cueWin = [950 1550];
if nargin < 1, opts = struct(); end
f = fieldnames(d);
for k = 1:numel(f), if ~isfield(opts, f{k}), opts.(f{k}) = d.(f{k}); end, end
if exist(opts.runFolder, 'dir') ~= 7, error('make_figure_rasters: run folder not found: %s', opts.runFolder); end

cfg = fileread(fullfile(opts.runFolder, 'config.txt'));
names = {}; n = [];
for g = 0:9
    tn = regexp(cfg, sprintf('group_name_%d\\s+(\\S+)', g), 'tokens', 'once');
    tk = regexp(cfg, sprintf('(?m)^n_%d\\s+(\\d+)', g), 'tokens', 'once');
    if isempty(tn) || isempty(tk), break; end
    names{end + 1} = tn{1}; n(end + 1) = str2double(tk{1}); %#ok<AGROW>
end
first = [0 cumsum(n(1:end - 1))];
nTot = sum(n);
asm = read_lines(fullfile(opts.runFolder, 'target_assemblies_train.txt'));
cue = read_lines(fullfile(opts.runFolder, 'partial_cues_test.txt'));
settle = cfg_num(cfg, 'pattern_settle_duration', 1000) + cfg_num(cfg, 'memory_startup_duration_ms', 10);
stim = cfg_num(cfg, 'stim_duration', 20); isi = cfg_num(cfg, 'inter_stim_interval', 210);
onsets = settle + (0:numel(asm) - 1) * (stim + isi);

cls = ones(nTot, 1);                                     % 1 other PC
for g = 1:numel(names)
    r = first(g) + (1:n(g));
    if strcmpi(names{g}, 'basket'), cls(r) = 4; elseif ~isempty(strfind(lower(names{g}), 'mfa')), cls(r) = 5; end
end
for p = 1:numel(asm)
    cls(asm{p} + 1) = 3;                                 % assembly cells
    if p <= numel(cue), cls(cue{p} + 1) = 2; end         % cued cells (the partial cue)
end
nPC = n(strcmpi(names, 'pyramidal')); if isempty(nPC), nPC = n(1); end

C.other = [0.45 0.45 0.45]; C.cued = [0.13 0.40 0.80]; C.uncued = [0.55 0.17 0.75];
C.basket = [0.85 0.15 0.15]; C.mfa = [0.10 0.55 0.20]; C.shade = [0.80 0.89 0.97]; C.ink = [26 26 26] / 255;
cols = {C.other, C.cued, C.uncued, C.basket, C.mfa};
font = 'Times New Roman';
if isempty(opts.parent)
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 10.7 2.8], 'InvertHardcopy', 'off');
else
    fig = opts.parent;
end
ov = axes('Parent', fig, 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]); hold(ov, 'on');
text(ov, 0.009, 0.975, opts.letter, 'FontSize', 15, 'FontWeight', 'bold', 'FontName', font, 'Color', C.ink, ...
     'VerticalAlignment', 'top');
ttlRow = opts.title;
if isempty(ttlRow) && ~isempty(opts.scaleKey)
    ttlRow = sprintf('%s (N = %s)', paper_net(opts.scaleKey), regexprep(sprintf('%d', nTot), '(\\d)(?=(\\d{3})+$)', '$1,'));
elseif isempty(ttlRow)
    ttlRow = 'Network activity in the three phases';
end
text(ov, 0.033, 0.965, ttlRow, 'FontSize', 11, 'FontWeight', 'bold', ...
     'FontName', font, 'Color', C.ink, 'VerticalAlignment', 'top');
lab = {'Other PCs', 'Cued cells', 'Rest of the assembly', 'Basket', 'MFA ORDEN'};
kx = 0.45;
step = [0.085 0.085 0.150 0.065 0.09];
for g = 1:5 * opts.showKey
    plot(ov, kx, 0.950, '.', 'Color', cols{g}, 'MarkerSize', 14);
    text(ov, kx + 0.009, 0.950, lab{g}, 'FontSize', 8, 'FontName', font, 'Color', C.ink, 'VerticalAlignment', 'middle');
    kx = kx + step(g);
end

ph = {'rest', 'train', 'partial'};
ttl = {'(i) Spontaneous activity', '(ii) Training: first presentation of each pattern', '(iii) Partial-cue retrieval'};
win = {opts.restWin, opts.cueWin, opts.cueWin};
x0 = 0.078; gap = 0.055; w = (0.985 - x0 - 2 * gap) / 3;
for k = 1:3
    [t, id] = read_phase(opts.runFolder, names, first, ph{k});
    ax = axes('Parent', fig, 'Position', [x0 + (k - 1) * (w + gap), 0.25, w, 0.48]); hold(ax, 'on');
    yl = [-1 nTot];
    if k > 1
        for p = 1:numel(onsets)
            on = onsets(p);
            patch(ax, on + [0 stim stim 0], yl([1 1 2 2]), C.shade, 'EdgeColor', 'none');
        end
    end
    m = t >= win{k}(1) & t <= win{k}(2);
    t = t(m); id = id(m);
    c = cls(id + 1);
    if k == 2, c(c == 3) = 2; end                        % training: every assembly cell is stimulated
    if k == 1, c(c == 2 | c == 3) = 1; end               % rest: no assemblies are active by design
    msz = [3 5 5 4 4];
    for g = [1 4 5 3 2]
        q = c == g;
        if any(q), plot(ax, t(q), id(q), '.', 'Color', cols{g}, 'MarkerSize', msz(g)); end
    end
    set(ax, 'XLim', win{k}, 'YLim', yl, 'XTick', linspace(win{k}(1), win{k}(2), 3), 'YTick', [0 nPC], ...
        'Box', 'off', 'TickDir', 'out', 'Layer', 'top', 'FontName', font, 'FontSize', 8, 'Color', 'none', ...
        'XColor', [0.2 0.2 0.2], 'YColor', [0.2 0.2 0.2], 'LineWidth', 0.7);
    xlabel(ax, 'Time (ms)');
    if k == 1, ylabel(ax, 'Neuron ID'); end
    title(ax, ttl{k}, 'FontSize', 9, 'FontWeight', 'bold', 'FontName', font, 'HorizontalAlignment', 'left', ...
          'Position', [win{k}(1), yl(2) + 0.04 * diff(yl)], 'VerticalAlignment', 'bottom');
end
end

function [t, id] = read_phase(folder, names, first, phase)
t = []; id = [];
for g = 1:numel(names)
    f = fullfile(folder, sprintf('spikes_%s_%s.txt', names{g}, phase));
    if exist(f, 'file') ~= 2, error('make_figure_rasters: %s not found', f); end
    s = dir(f);
    if s.bytes == 0, continue; end
    M = dlmread(f);
    id = [id; M(:, 1) + first(g)]; t = [t; M(:, 2)]; %#ok<AGROW>
end
end

function L = read_lines(f)
L = {};
if exist(f, 'file') ~= 2, error('make_figure_rasters: %s not found', f); end
txt = strsplit(fileread(f), sprintf('\n'));
for i = 1:numel(txt)
    v = sscanf(txt{i}, '%f')';
    if ~isempty(v), L{end + 1} = v; end %#ok<AGROW>
end
end

function v = cfg_num(cfg, key, def)
tk = regexp(cfg, ['(?m)^' key '\s+([-\d.eE]+)'], 'tokens', 'once');
if isempty(tk), v = def; else, v = str2double(tk{1}); end
end
