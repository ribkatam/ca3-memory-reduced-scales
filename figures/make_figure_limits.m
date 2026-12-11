function res = make_figure_limits(opts)
%MAKE_FIGURE_LIMITS Figure 4: retrieval across protocol variations at every scale.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

d.trialFolders      = {};
d.scaleKeys         = {'0.0001', '0.001', '0.01'};
d.trialFolder       = '';
d.base              = '';          % '' = condition with the most seeds (each scale)
d.retrievalWindowMs = [10 20];
d.cueOnsetOffsetMs  = 0;
d.spikeSource       = 'auto';
d.out               = 'figure_limits';
d.parent            = [];          % uipanel of a combined figure ([] = own figure)
d.letters           = 'CDEF';
d.export            = true;
d.frames            = false;       % true = grey box around each panel
d.offTarget         = false;       % true = thin off-target strip under each panel (values are in the CSV)
d.series            = {'training', 'cue', 'patterns', 'size'};
d.widths            = [];          % relative panel widths, one per series ([] = equal), e.g. [2 1 1 1]
if nargin < 1, opts = struct(); end
f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(opts, f{k}), opts.(f{k}) = d.(f{k}); end
end
if isempty(opts.trialFolders) && ~isempty(opts.trialFolder), opts.trialFolders = {opts.trialFolder}; end
if ischar(opts.trialFolders), opts.trialFolders = {opts.trialFolders}; end
use = find(~cellfun(@isempty, opts.trialFolders));
if isempty(use), error('Set opts.trialFolders to the trial folder of each scale.'); end

all4 = {'training', 'cue', 'patterns', 'size'};
[ok, at] = ismember(opts.series, all4);
if ~all(ok), error('opts.series: unknown series %s.', strjoin(opts.series(~ok), ', ')); end
nS = numel(opts.series);
SC = struct('key', {}, 'label', {}, 'color', {}, 'style', {}, 'base', {}, 'cond', {}, 'R', {}, 'series', {});
for u = use
    fol = regexprep(opts.trialFolders{u}, '[\\/]+$', '');
    if exist(fol, 'dir') ~= 7, error('Trial folder not found: %s', fol); end
    key = opts.scaleKeys{u};
    [lab, col, sty] = paper_net(key);
    [cond, B] = conditions(fol, opts.base);
    fprintf('%s: baseline %s (%d runs)\n', key, B.name, B.nSeeds);
    frac = B.c / B.a;
    isCue  = [cond.p] == B.p & [cond.a] == B.a & [cond.t] == B.t;
    isPat  = [cond.a] == B.a & [cond.c] == B.c & [cond.t] == B.t;
    isSize = [cond.p] == B.p & [cond.t] == B.t & (abs([cond.c] - floor([cond.a] * frac)) < 0.5 | ...
             abs([cond.c] - round([cond.a] * frac)) < 0.5);
    isTrain = [cond.p] == B.p & [cond.a] == B.a & [cond.c] == B.c;
    ser = struct('key', all4, ...
        'sel', {find(isTrain), find(isCue), find(isPat), find(isSize)}, ...
        'x', {[cond(isTrain).t], 100 * (1 - [cond(isCue).c] / B.a), [cond(isPat).p], [cond(isSize).a] / B.a}, ...
        'xbase', {B.t, 100 * (1 - B.c / B.a), B.p, 1});
    ser = ser(at);
    need = unique([ser.sel]);
    R = cell(1, numel(cond));
    for k = need
        o = struct('noFigure', true, 'retrievalWindowMs', opts.retrievalWindowMs, ...
                   'cueOnsetOffsetMs', opts.cueOnsetOffsetMs, 'spikeSource', opts.spikeSource, 'cueLengthMs', []);
        o.networks = {cond(k).name, cond(k).folder};
        o.out = opts.out;
        try
            nets = make_figure2(o);
            R{k} = struct('recon', nets{1}.reconT, 'recall', nets{1}.recalled, 'off', nets{1}.offT, 'nRuns', nets{1}.nRuns);
            fprintf('  %-8s %-22s %2d runs, %3d cues: reconstruction %6.1f%%, uncued recalled %5.1f%%, off-target %5.2f%%\n', ...
                    key, cond(k).name, R{k}.nRuns, numel(R{k}.recon), fmean(R{k}.recon), fmean(R{k}.recall), fmean(R{k}.off));
        catch err
            warning('CA3:Limits', 'Skipping %s %s: %s', key, cond(k).name, err.message);
        end
    end
    SC(end + 1) = struct('key', key, 'label', lab, 'color', col, 'style', sty, 'base', B, 'cond', cond, ...
                         'R', {R}, 'series', ser); %#ok<AGROW>
end
nSc = numel(SC);

S.ink = [26 26 26] / 255; S.muted = [102 102 102] / 255; S.grid = [230 230 230] / 255;
S.frame = [189 189 189] / 255; S.edge = [43 43 43] / 255; S.font = 'Times New Roman'; S.frames = opts.frames;
xlabels = struct('training', 'Training presentations', 'cue', 'Pattern degradation (% of assembly)', ...
                 'patterns', 'Stored patterns', 'size', 'Assembly size (\times baseline)');
titles  = struct('training', 'Amount of training', 'cue', 'Pattern degradation', 'patterns', 'Number of patterns', ...
                 'size', 'Assembly size');
if isempty(opts.parent)
    fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 10.7 5.4], ...
                 'PaperUnits', 'inches', 'PaperSize', [10.7 5.4], 'PaperPosition', [0 0 10.7 5.4], 'InvertHardcopy', 'off');
else
    fig = opts.parent;
end
ov = axes('Parent', fig, 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
hold(ov, 'on');
x0 = 0.008; gapF = 0.010;
if isempty(opts.widths), opts.widths = ones(1, nS); end
if numel(opts.widths) ~= nS, error('opts.widths needs one value per series.'); end
fws = (0.984 - gapF * (nS - 1)) * opts.widths(:)' / sum(opts.widths);
fxs = x0 + [0 cumsum(fws(1:end - 1) + gapF)];
ax0 = 0.066;
rngState = rng; rng(1);
keyAx = []; axBs = []; hiAll = 0;
for s = 1:nS
    skey = opts.series{s};
    fx = fxs(s); fw = fws(s);
    panel_frame(ov, [fx 0.010 fx + fw 0.990], opts.letters(s), titles.(skey), S);
    if opts.offTarget
        axT = axes('Parent', fig, 'Position', [fx + ax0, 0.385, fw - ax0 - 0.012, 0.500]); hold(axT, 'on');
        axB = axes('Parent', fig, 'Position', [fx + ax0, 0.150, fw - ax0 - 0.012, 0.150]); hold(axB, 'on');
    else
        axT = axes('Parent', fig, 'Position', [fx + ax0, 0.180, fw - ax0 - 0.012, 0.700]); hold(axT, 'on');
        axB = [];
    end
    allx = []; lo = 0; hiO = 0;
    for q = 1:nSc, xs = SC(q).series(s).x; allx = [allx xs(:)']; end %#ok<AGROW>
    if isempty(allx)
        text(axT, 0.5, 0.5, 'no runs for this series', 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
             'FontName', S.font, 'FontSize', 8, 'Color', S.muted);
        set(axT, 'XTick', [], 'YTick', []); set(axB, 'Visible', 'off');
        continue;
    end
    ux = unique(allx);
    if numel(ux) > 1, span = max(ux) - min(ux); else, span = max(1, abs(ux)); end
    xl = [min(ux) - 0.08 * span, max(ux) + 0.08 * span];
    jw = 0.010 * span;
    for q = 1:nSc
        sr = SC(q).series(s);
        sel = sr.sel; x = sr.x;
        okR = ~cellfun(@isempty, SC(q).R(sel)); sel = sel(okR); x = x(okR);
        [x, o] = sort(x); sel = sel(o);
        dx = (q - (nSc + 1) / 2) * 0.016 * span;      % scales side by side at the same x
        col = SC(q).color; light = 0.55 * [1 1 1] + 0.45 * col;
        mR = nan(size(x)); mO = mR;
        for j = 1:numel(x)
            r = SC(q).R{sel(j)};
            v = r.recon(isfinite(r.recon));
            plot(axT, x(j) + dx + (rand(size(v)) - 0.5) * 2 * jw, v, '.', 'Color', light, 'MarkerSize', 6);
            mR(j) = fmean(r.recon); mO(j) = fmean(r.off);
            if ~isempty(v), lo = min(lo, min(v)); end
        end
        plot(axT, x + dx, mR, ['o' SC(q).style], 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 4, 'LineWidth', 1.5);
        hiAll = max([hiAll mO(isfinite(mO))]);
        if opts.offTarget, plot(axB, x + dx, mO, ['o' SC(q).style], 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 3, 'LineWidth', 1.2); end
        jb = find(abs(x - sr.xbase) < 1e-9, 1);
        if ~isempty(jb) && isfinite(mR(jb))
            plot(axT, x(jb) + dx, mR(jb), 'o', 'MarkerSize', 9, 'MarkerEdgeColor', S.ink, 'MarkerFaceColor', 'none', 'LineWidth', 0.9);
        end
        SC(q).series(s).xs = x; SC(q).series(s).selUsed = sel;
    end
    lo = min(0, 20 * floor(lo / 20));
    style_axes(axT, S); grid_y(axT, S);
    set(axT, 'XLim', xl, 'YLim', [lo 105], 'YTick', lo:20:100, 'XTick', ux, 'XTickLabel', {});
    tk = ux;
    if strcmp(skey, 'cue'), tk = 10 * unique(round(ux / 10)); end   % scales round the cue differently; ticks every 10%
    if opts.offTarget
        style_axes(axB, S); grid_y(axB, S);
        set(axB, 'XLim', xl, 'XTick', tk, 'XTickLabel', thin_labels(tk, xl, skey));
        set(axT, 'XTick', tk);
        axBs(end + 1) = axB; %#ok<AGROW>
        xlabel(axB, xlabels.(skey));
        if s == 1, ylabel(axB, sprintf('Off-target\n(%%)')); end
    else
        set(axT, 'XTick', tk, 'XTickLabel', thin_labels(tk, xl, skey));
        xlabel(axT, xlabels.(skey));
    end
    if s == 1, ylabel(axT, 'Reconstruction (%)'); end
    if strcmp(skey, 'patterns') || (isempty(keyAx) && s == nS), keyAx = axT; end
end
rng(rngState);
top = max(1, ceil(1.2 * hiAll));
for a = axBs, set(a, 'YLim', [0 top], 'YTick', [0 top]); end
if ~isempty(keyAx)
    xl = get(keyAx, 'XLim'); yl = get(keyAx, 'YLim');
    xk = xl(1) + 0.06 * diff(xl);
    for q = 1:nSc
        yk = yl(1) + (0.50 - 0.10 * (q - 1)) * diff(yl);
        plot(keyAx, xk + [0 0.12] * diff(xl), yk * [1 1], SC(q).style, 'Color', SC(q).color, 'LineWidth', 1.5);
        plot(keyAx, xk + 0.06 * diff(xl), yk, 'o', 'Color', SC(q).color, 'MarkerFaceColor', SC(q).color, 'MarkerSize', 4);
        text(keyAx, xk + 0.15 * diff(xl), yk, SC(q).label, 'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink);
    end
    yk = yl(1) + (0.50 - 0.10 * nSc) * diff(yl);
    plot(keyAx, xk + 0.06 * diff(xl), yk, 'o', 'MarkerSize', 8, 'MarkerEdgeColor', S.ink, 'MarkerFaceColor', 'none', 'LineWidth', 0.9);
    text(keyAx, xk + 0.15 * diff(xl), yk, 'baseline', 'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink);
end
if opts.export
    paper_finalize(fig);
    print(fig, [opts.out '.png'], '-dpng', '-r300');
    print(fig, [opts.out '.pdf'], '-dpdf');
    print(fig, [opts.out '.svg'], '-dsvg');
end

fid = fopen([opts.out '_limits.csv'], 'w');
fprintf(fid, ['scale,series,condition,x,runs,cues,reconstruction_mean,reconstruction_min,reconstruction_max,' ...
              'uncued_recalled_mean,off_target_mean,off_target_max\n']);
for q = 1:nSc
    for s = 1:nS
        sr = SC(q).series(s);
        if ~isfield(sr, 'xs') || isempty(sr.xs), continue; end
        for j = 1:numel(sr.xs)
            k = sr.selUsed(j); r = SC(q).R{k}; v = r.recon(isfinite(r.recon)); w = r.off(isfinite(r.off));
            if isempty(v), v = NaN; end
            if isempty(w), w = NaN; end
            fprintf(fid, '%s,%s,%s,%g,%d,%d,%.3f,%.3f,%.3f,%.3f,%.4f,%.4f\n', SC(q).key, sr.key, SC(q).cond(k).name, ...
                    sr.xs(j), r.nRuns, numel(r.recon), fmean(r.recon), min(v), max(v), fmean(r.recall), fmean(r.off), max(w));
        end
    end
end
fclose(fid);
fprintf('Wrote %s_limits.csv\n', opts.out);
res = struct('scales', {SC});
end

function [cond, B] = conditions(trialFolder, base)
dd = dir(fullfile(trialFolder, 'p*_a*_c*_t*'));
cond = struct('name', {}, 'folder', {}, 'p', {}, 'a', {}, 'c', {}, 't', {}, 'nSeeds', {});
for k = 1:numel(dd)
    if ~dd(k).isdir, continue; end
    tok = regexp(dd(k).name, '^p(\d+)_a(\d+)_c(\d+)_t(\d+)$', 'tokens', 'once');
    if isempty(tok), continue; end
    v = str2double(tok);
    fol = fullfile(trialFolder, dd(k).name);
    cond(end + 1) = struct('name', dd(k).name, 'folder', fol, 'p', v(1), 'a', v(2), 'c', v(3), 't', v(4), ...
                           'nSeeds', count_runs(fol)); %#ok<AGROW>
end
cond = cond([cond.nSeeds] > 0);
if isempty(cond), error('No condition folders (p*_a*_c*_t* with run folders inside) in %s', trialFolder); end
if isempty(base)
    cand = find([cond.nSeeds] == max([cond.nSeeds]));
    score = zeros(size(cand));
    for q = 1:numel(cand)
        c0 = cond(cand(q)); fr = c0.c / c0.a;
        score(q) = sum([cond.p] == c0.p & [cond.a] == c0.a & [cond.t] == c0.t) + ...
                   sum([cond.a] == c0.a & [cond.c] == c0.c & [cond.t] == c0.t) + ...
                   sum([cond.p] == c0.p & [cond.t] == c0.t & abs([cond.c] ./ [cond.a] - fr) < 0.026) + ...
                   sum([cond.p] == c0.p & [cond.a] == c0.a & [cond.c] == c0.c);
    end
    [~, iq] = max(score); ib = cand(iq);
else
    ib = find(strcmp({cond.name}, base), 1);
    if isempty(ib), error('opts.base = %s is not a condition folder of %s', base, trialFolder); end
end
B = cond(ib);
end

function lab = thin_labels(x, xl, key)
if strcmp(key, 'size'), lab = arrayfun(@(v) sprintf('%g', round(v * 100) / 100), x, 'UniformOutput', false);
else, lab = arrayfun(@(v) sprintf('%g', round(v)), x, 'UniformOutput', false); end
last = -Inf;
for k = 1:numel(x)
    if (x(k) - last) < 0.08 * diff(xl), lab{k} = ''; else, last = x(k); end
end
end

function n = count_runs(folder)
n = 0;
a = dir(fullfile(folder, 'assembly_*'));
for i = 1:numel(a)
    if ~a(i).isdir, continue; end
    s = dir(fullfile(folder, a(i).name, 'seed_*'));
    for j = 1:numel(s)
        if s(j).isdir && exist(fullfile(folder, a(i).name, s(j).name, 'config.txt'), 'file') == 2, n = n + 1; end
    end
end
if n == 0 && exist(fullfile(folder, 'config.txt'), 'file') == 2, n = 1; end
end

function m = fmean(x)
x = x(isfinite(x));
if isempty(x), m = NaN; else, m = mean(x); end
end

function style_axes(ax, S)
set(ax, 'FontName', S.font, 'FontSize', 8, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 0.7, ...
    'XColor', [0.2 0.2 0.2], 'YColor', [0.2 0.2 0.2], 'Color', 'none');
end

function grid_y(ax, S)
set(ax, 'YGrid', 'on', 'GridColor', S.grid, 'GridAlpha', 1);
end

function panel_frame(ov, r, letter, ttl, S)
if S.frames
    rectangle(ov, 'Position', [r(1) r(2) r(3) - r(1) r(4) - r(2)], 'EdgeColor', S.frame, 'LineWidth', 0.8);
end
text(ov, r(1) + 0.009, r(4) - 0.012, letter, 'FontSize', 15, 'FontWeight', 'bold', 'VerticalAlignment', 'top', ...
     'FontName', S.font, 'Color', S.ink);
text(ov, r(1) + 0.036, r(4) - 0.018, ttl, 'FontSize', 11, 'FontWeight', 'bold', 'VerticalAlignment', 'top', ...
     'FontName', S.font, 'Color', S.ink);
end
