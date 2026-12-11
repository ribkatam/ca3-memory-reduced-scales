function nets = make_figure2(opts)
%MAKE_FIGURE2 Figure 3: retrieval across network sizes.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

d.networks = {'0.0001',   'results/ca3_bio_s1e-4';
              '0.001',    'results/ca3_bio_s1e-3';
              '0.01',     'results/ca3_bio_s1e-2';
              'Large scale', 'results/ca3_full'};
d.assemblySize   = [];        % [] = any; or e.g. 20 to keep only runs with that assembly size
d.populationSizes = [];       % [] = config / spike-file headers / network_final.dat; or [nPC nBasket nMFA]
d.rasterPattern  = 3;         % 1-based pattern shown in A (pattern 3 = "P3 cue")
d.rasterWindow   = [-25 70];  % ms around cue onset for A
d.maxRasterRows  = 45;        % groups larger than this are subsampled in A
d.psthWindow     = [-20 60];  % ms around cue onset for B
d.binMs          = 2;         % PSTH bin width
d.responseWindow = [0 30];    % ms after onset for participation / spike counts (D)
d.retrievalWindowMs = [10 20];% response window (ms after cue onset), as Figure 1's S.retrievalWindowMs
d.cueOnsetOffsetMs = 'auto';  % ms added to the config-derived cue onset (Figure 1's S.cueOnsetOffsetMs);
d.spikeSource    = 'auto';    % 'auto' (binary first, as in Figure 1) | 'dat' | 'txt'
d.restRasterStartMs = 60000;  % rest-only networks: raster window starts here (+ rasterWindow)
d.originalLayout = [];        % spk_*.dat folders: [assemSize cueEnd1..P asmEnd1..P], e.g. [275 138 413 688 275 550 825]
d.cueLengthMs    = [];        % [] = cue shading measured from the cued PCs' train; 20 = every network; or one value per network
d.tableColor     = 'network'; % fingerprint panel: 'network' (each column in its network's colour) | 'blue' | 'gray' | 'purple' | 'orange'
d.fingerprintPanel = false;   % false = D shows the specificity matrices and the fingerprint goes to <out>_fingerprint.csv;
d.keepSpikes     = false;     % true = keep each run's spikes and config in net.runs (make_figure3)
d.noFigure       = false;     % true = analysis only (used by make_figure3); returns the networks
d.showNotes      = false;     % true = gray explanatory text under the panels and raster footers
d.frames         = false;
d.largeScaleReconPct = [85.3 91.1 92.5];
d.largeScaleReconMeanPct = 89.7;   % the table mean, from the unrounded per-cue values (label only)
d.allTypesLargeScale = true; % true = the large-scale raster in A also shows its five other interneuron types
d.rasterCounts   = false;     % true = 'shown of total' at the right of each raster row     % true = grey box around each panel
d.panelCOffTarget = false;    % true = panel C also plots off-target PCs (shown in D and in Figure 1 otherwise)
d.out            = 'figure2';
if nargin < 1, opts = struct(); end
f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(opts, f{k}), opts.(f{k}) = d.(f{k}); end
end

S.ink = [26 26 26]/255;  S.muted = [102 102 102]/255;  S.grid = [230 230 230]/255;
S.frame = [189 189 189]/255;  S.edge = [43 43 43]/255;
S.cue = hex2rgb('#dbe8f7');  S.pcc = hex2rgb('#bcd3ef');
S.font = 'Times New Roman';
S.frames = opts.frames;
S.showNotes = opts.showNotes;
S.panelCOffTarget = opts.panelCOffTarget;
S.tableColor = lower(opts.tableColor);
S.net = [hex2rgb('#E69F00'); hex2rgb('#56B4E9'); hex2rgb('#CC79A7'); hex2rgb('#000000')];
S.netStyle = {'-', '--', ':', '-'};
S.cls.keys   = {'cued', 'uncued', 'other_pc', 'basket', 'mfa'};
S.cls.labels = {'Cued PCs', 'Uncued assembly PCs', 'Other PCs', 'Basket', 'MFA ORDEN'};
S.cls.colors = [hex2rgb('#1f6fd1'); hex2rgb('#8e44ad'); hex2rgb('#7a7a7a'); ...
                hex2rgb('#d1342f'); hex2rgb('#1f9e4a')];
S.rows.keys   = {'cued', 'uncued', 'other_asm', 'other_pc', 'basket', 'mfa'};
S.rows.labels = {'Cued', 'Uncued', sprintf('Other\nassemblies'), 'Other PCs', 'Basket', 'MFA ORDEN'};
S.rows.colors = [hex2rgb('#1f6fd1'); hex2rgb('#8e44ad'); hex2rgb('#b9a3d6'); ...
                 hex2rgb('#7a7a7a'); hex2rgb('#d1342f'); hex2rgb('#1f9e4a')];
S.rows.share  = [0.13 0.13 0.15 0.25 0.15 0.15];
S.extra.pat    = {'axo', 'cck', 'bistrat', 'ivy', 'quad'};
S.extra.keys   = {'axo', 'cck', 'bis', 'ivy', 'quad'};
S.extra.labels = {'Axo-axonic', 'Basket CCK+', 'Bistratified', 'Ivy', 'QuadD-LM'};
S.extra.colors = [hex2rgb('#8c510a'); hex2rgb('#bf812d'); hex2rgb('#35978f'); hex2rgb('#7570b3'); hex2rgb('#e6ab02')];
switch lower(opts.tableColor)
    case 'blue',   pal = {'#f2f7fb', '#d1e5f0', '#92c5de', '#4393c3', '#2166ac'};   % blue half of Figure 1D(i)
    case 'gray',   pal = {'#f7f7f7', '#e0e0e0', '#bdbdbd', '#878787', '#4d4d4d'};
    case 'purple', pal = {'#f6f3f9', '#dadaeb', '#bcbddc', '#9e9ac8', '#6a51a3'};
    case 'orange', pal = {'#fdf0e8', '#fddbc7', '#f4a582', '#d6604d', '#b2182b'};   % red half of Figure 1D(i)
    case 'network', pal = {'#ffffff', '#000000'};   % unused: columns take the network colours
    otherwise, error('opts.tableColor must be network, blue, gray, purple or orange.');
end
S.rank = interp_cmap(pal, 256);

edges = opts.psthWindow(1):opts.binMs:opts.psthWindow(2);
nNet = size(opts.networks, 1);
nets = cell(1, nNet);
synthetic = false;
for k = 1:nNet
    nets{k} = analyse_network(opts.networks{k, 1}, opts.networks{k, 2}, opts, edges);
    nets{k}.synthetic = has_marker(opts.networks{k, 2});
    if numel(opts.cueLengthMs) == nNet && ~nets{k}.isRest, nets{k}.stim = opts.cueLengthMs(k); end
    synthetic = synthetic || nets{k}.synthetic;
end
[~, order] = sort(cellfun(@(n) n.totalNeurons, nets));
nets = nets(order);
cols = zeros(nNet, 3); S.netStyle = cell(1, nNet);
for k = 1:nNet
    [nets{k}.disp, cols(k, :), S.netStyle{k}] = paper_net(nets{k}.label);   % colour belongs to the scale
    nets{k}.color = cols(k, :); nets{k}.lineStyle = S.netStyle{k};
end
if opts.noFigure, return; end

big = opts.allTypesLargeScale && any(cellfun(@(n) ~isempty(n.raster) && isfield(n.raster.rows, 'axo'), nets));
if big, figH = 11.8; else, figH = 11.0; end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 10.7 figH], ...
             'PaperUnits', 'inches', 'PaperSize', [10.7 figH], 'PaperPosition', [0 0 10.7 figH], ...
             'InvertHardcopy', 'off');
ov = axes('Parent', fig, 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
hold(ov, 'on');
if big, yA = 0.600; yB = 0.358; yC = 0.350; dB = -0.040; else, yA = 0.640; yB = 0.398; yC = 0.390; dB = 0; end
panel_frame(ov, [0.008 yA 0.995 0.996], 'A', 'Partial-cue retrieval across network scales', S);
panel_frame(ov, [0.008 yB 0.995 yA - 0.008], 'B', 'Peri-cue firing of each cell class', S);
panel_frame(ov, [0.008 0.004 0.330 yC], 'C', 'Reconstruction', S);
if opts.fingerprintPanel, dTitle = 'Network fingerprint'; else, dTitle = 'Assembly specificity'; end
panel_frame(ov, [0.340 0.004 0.995 yC], 'D', dTitle, S);

if opts.showNotes, ra = [0.120 0.752 0.860 0.165]; else, ra = [0.120 0.700 0.860 0.205]; end
if big, ra = [0.120 0.655 0.860 0.255]; end
panel_a(fig, ov, ra, nets, cols, opts, S);
panel_b(fig, ov, [0.080 0.448 + dB 0.905 0.128], nets, cols, edges, S, opts.retrievalWindowMs);
if opts.showNotes, rc = [0.075 0.098 0.235 0.245]; else, rc = [0.075 0.075 0.235 0.265]; end
if big, rc(4) = rc(4) - 0.038; end
panel_c(fig, rc, nets, cols, S);
note(ov, 0.020, 0.030, sprintf(['Dots: individual cue presentations (seed x pattern); bar and number: mean. Response: PCs ' ...
     'with a spike %d-%d ms after cue onset.\nReconstruction = (PCC - PCC of the cue alone) / (1 - PCC of the cue alone), ' ...
     'PCC against the stored assembly.'], opts.retrievalWindowMs(1), ...
     opts.retrievalWindowMs(2)), S);
if opts.fingerprintPanel
    panel_d(fig, ov, [0.712 0.082 0.240 0.262], nets, cols, S);
    note(ov, 0.540, 0.030, sprintf(['Values printed; shading ranks the networks within each row (light = lowest, ' ...
         'dark = highest),\nnot better or worse. Recall rows: means over cue events (C).\nFiring rows: %d-%d ms after ' ...
         'the cue.'], opts.responseWindow(1), opts.responseWindow(2)), S);
else
    if big, rsp = [0.425 0.060 0.545 0.232]; else, rsp = [0.425 0.060 0.545 0.268]; end
    panel_spec(fig, ov, rsp, nets, S);
    note(ov, 0.540, 0.012, sprintf(['Rows: cued pattern; columns: fraction of the cells that fire %d-%d ms after cue onset ' ...
         '(own assembly: uncued cells only). Mean over cue presentations.'], opts.retrievalWindowMs(1), ...
         opts.retrievalWindowMs(2)), S);
end
write_fingerprint(opts.out, nets);

if synthetic
    wm = axes('Parent', fig, 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
    text(wm, 0.5, 0.5, sprintf('SYNTHETIC PREVIEW DATA\nlayout only, not results'), 'Rotation', 28, ...
         'FontSize', 46, 'FontWeight', 'bold', 'Color', [0.97 0.86 0.86], 'HorizontalAlignment', 'center', ...
         'FontName', S.font);
end

paper_finalize(fig);   % 18 cm wide, printed type sizes (paper_style)
print(fig, [opts.out '.png'], '-dpng', '-r300');
print(fig, [opts.out '.pdf'], '-dpdf');
print(fig, [opts.out '.svg'], '-dsvg');
write_events(opts.out, nets);
fprintf('Wrote %s.png/.pdf/.svg, %s_events.csv and %s_fingerprint.csv\n', opts.out, opts.out, opts.out);
for k = 1:numel(nets)
    if nets{k}.isRest
        fprintf('  %s: N = %d, rest-only recording (%.0f s), no cue events\n', nets{k}.label, ...
                nets{k}.totalNeurons, nets{k}.durationMs / 1000);
    else
        fprintf('  %s: N = %d, %d runs, %d cue events, reconstruction %.1f%% (mean), off-target %.2f%%\n', ...
                nets{k}.label, nets{k}.totalNeurons, nets{k}.nRuns, numel(nets{k}.events), ...
                mean(nets{k}.reconT(isfinite(nets{k}.reconT))), mean(nets{k}.offT));
    end
end
end

function spk = read_group_spikes(runFolder, groupName, classKey, phase, source)
short = struct('pc', 'p', 'basket', 'b', 'mfa', 'o');
textShort = struct('pc', 'pyra', 'basket', 'b', 'mfa', 'o');
name = safe_stem(groupName);
binary = {sprintf('spike_%s_%s.dat', short.(classKey), phase), sprintf('spike_%s_%s.dat', name, phase)};
txt = {sprintf('spikes_%s_%s.txt', name, phase), sprintf('spikes_%s_%s.txt', textShort.(classKey), phase), ...
       sprintf('spikes_%s_%s', textShort.(classKey), phase), sprintf('spikes_%s_%s.txt', short.(classKey), phase)};
if strcmp(source, 'txt'), cand = [txt binary]; else, cand = [binary txt]; end
if strcmp(source, 'dat'), cand = binary; end
roots = {runFolder, fullfile(runFolder, 'dat_files')};
selected = '';
for rr = 1:numel(roots)
    for cc = 1:numel(cand)
        p = fullfile(roots{rr}, cand{cc});
        if exist(p, 'file') == 2, selected = p; break; end
    end
    if ~isempty(selected), break; end
end
if isempty(selected)
    error('Missing %s-cue spikes for %s in %s (expected e.g. spike_%s_%s.dat or spikes_%s_%s.txt).', ...
          phase, groupName, runFolder, short.(classKey), phase, name, phase);
end
[~, ~, ext] = fileparts(selected);
if strcmpi(ext, '.dat')
    spk = read_binary_spikes(selected);
else
    info = dir(selected);
    if info.bytes == 0
        spk = zeros(0, 2);
    else
        spk = load(selected);          % rows: neuronId time_ms (ca3_main_fixed.cpp writeSpikeFile)
        spk = double(spk(:, 1:2));
    end
end
[~, idx] = sort(spk(:, 2));
spk = spk(idx, :);
end

function [spk, n] = read_binary_spikes(file)
[raw, n] = read_carlsim_spk(file, ~has_spikereader());
if has_spikereader()
    SR = SpikeReader(file);
    x = SR.readSpikes(-1);             % 2 x N [time; local id]
    if isempty(x)
        spk = zeros(0, 2);
    else
        spk = double([x(2, :)' x(1, :)']);
    end
else
    spk = raw;
end
end

function tf = has_spikereader()
tf = exist('SpikeReader', 'class') == 8 || exist('SpikeReader', 'file') == 2;
end

function [spk, n] = read_carlsim_spk(file, readData)
if nargin < 2, readData = true; end
fid = fopen(file, 'r', 'ieee-le');
if fid < 0, error('Cannot open %s', file); end
c = onCleanup(@() fclose(fid));
sig = fread(fid, 1, 'int32');
if sig ~= 206661989
    error('%s is not a CARLsim spike file (signature %d).', file, sig);
end
ver = fread(fid, 1, 'float32');
n = NaN;
if ver >= 0.2 - 1e-6
    grid = fread(fid, 3, 'int32');
    n = prod(grid);
end
spk = zeros(0, 2);
if readData
    x = fread(fid, [2 Inf], 'int32');
    if ~isempty(x), spk = double([x(2, :)' x(1, :)']); end
end
end

function net = analyse_network(label, folder, opts, edges)
runs = find_runs(folder, opts.assemblySize);
if isempty(runs)
    if ~isempty(dir(fullfile(folder, 'spk_*.dat')))
        if ~isempty(opts.originalLayout)
            net = analyse_cued_original(label, folder, opts, edges);
            if ~isempty(net), return; end
            warning('CA3:NoCue', ['%s: no cue presentation found in the spikes of the cued PCs ' ...
                    '(opts.originalLayout); drawing it as a resting reference.'], label);
        end
        net = analyse_rest_network(label, folder, opts);
        return;
    end
    error(['%s: no run found in %s. Expected config (or config.txt), target_assemblies_train, ' ...
           'partial_cues_test and spike_p/b/o_partial.dat (or spk_*.dat files for a rest-only network).'], ...
          label, folder);
end
net = struct('label', label, 'events', [], 'raster', [], 'isRest', false);
net.folder = folder; net.isFullScale = false;
events = {};
for r = 1:numel(runs)
    wantRaster = (r == 1);
    [info, ev, rd] = analyse_run(runs(r).folder, runs(r).metrics, edges, opts, wantRaster);
    if r == 1
        net.n = info.n; net.totalNeurons = info.totalNeurons; net.stim = info.stim;
        net.assemblySize = info.assemblySize;
        net.cueOffset = info.cueOffset;
    end
    if ~isempty(rd), rd.seed = info.seed; net.raster = rd; end
    for e = 1:numel(ev), ev{e}.seed = info.seed; ev{e}.folder = runs(r).folder; ev{e}.run = r; end
    if opts.keepSpikes
        net.runs{r} = struct('folder', runs(r).folder, 'spk', info.spk, 'n', info.n, 'cfg', info.cfg);
    end
    events = [events ev]; %#ok<AGROW>
end
net.nRuns = numel(runs);
net = finalize_network(net, events, edges, opts);
end

function net = finalize_network(net, events, edges, opts)
label = net.label;
if isempty(net.raster)
    error('%s: pattern %d not found for the raster', label, opts.rasterPattern);
end
net.events = events;
lat = cellfun(@(e) e.cueLatency, events);
if any(isfinite(lat)) && median(lat(isfinite(lat))) > 3
    warning('CA3:CueLatency', ['%s: cued PCs first fire %.1f ms (median) after the computed cue onset. ' ...
            'If they fire as a regular train that starts late, set opts.cueOnsetOffsetMs (as in Figure 1).'], ...
            label, median(lat(isfinite(lat))));
end
net.cueLatencyMs = median(lat(isfinite(lat)));
cl = cellfun(@(e) e.cueLen, events);
if any(isfinite(cl)), net.stim = max(1, round(median(cl(isfinite(cl))))); end
if isscalar(opts.cueLengthMs), net.stim = opts.cueLengthMs; end
net.nSeeds = numel(unique(cellfun(@(e) e.seed, events)));
net.loadPct = 100 * net.assemblySize / net.n.pc;
net.basketPer100 = 100 * net.n.basket / net.n.pc;
net.mfaPer100 = 100 * net.n.mfa / net.n.pc;
centers = (edges(1:end-1) + edges(2:end)) / 2;
keys = {'cued', 'uncued', 'other_pc', 'basket', 'mfa'};
nE = numel(events);
for k = 1:numel(keys)
    M = cell2mat(cellfun(@(e) e.psth.(keys{k}), events, 'UniformOutput', false)');
    net.psthMean.(keys{k}) = mean(M, 1);
    if nE > 1
        net.psthSem.(keys{k}) = std(M, 0, 1) / sqrt(nE);
    else
        net.psthSem.(keys{k}) = zeros(size(net.psthMean.(keys{k})));
    end
    sm = conv(net.psthMean.(keys{k}), ones(1, 3) / 3, 'same');
    sel = centers >= 0 & centers <= net.stim + 15;
    c = centers(sel); [~, i] = max(sm(sel));
    net.peak.(keys{k}) = c(i);
end
net.recon = cellfun(@(e) e.recon, events);
net.pcc = cellfun(@(e) e.pcc, events);
net.pccCue = cellfun(@(e) e.pccCue, events);
net.offt = cellfun(@(e) e.other_pc_recruited, events);
net.recr = cellfun(@(e) e.uncued_recruited, events);
net.reconT = cellfun(@(e) e.reconT, events);            % reconstruction against the stored assembly (%)
net.recalled = cellfun(@(e) e.uncued_recalled, events); % uncued cells of the cued assembly that fire (%)
net.offT = cellfun(@(e) e.off_target, events);          % PCs outside the cued assembly that fire (%)
pat = cellfun(@(e) e.pattern, events);
P = numel(events{1}.spec) - 1;
net.spec = NaN(P, P + 1);
for p = 1:P
    sel = find(pat == p - 1);
    if isempty(sel), continue; end
    M = cell2mat(cellfun(@(e) e.spec(:)', events(sel), 'UniformOutput', false)');
    for q = 1:P + 1
        v = M(:, q); v = v(isfinite(v));
        if ~isempty(v), net.spec(p, q) = mean(v); end
    end
end
mx = max(net.psthMean.cued);
if mx > 1000   % > 1 spike per ms per cell is not possible at 1-ms resolution
    warning('CA3:CuedRate', ['%s: cued PCs reach %.0f Hz per cell in one bin (more than one spike per ms). ' ...
            'Check the spike file for repeated rows or a wrong cue event (see the onsets printed above).'], label, mx);
end
for k = 2:numel(keys)
    net.counts.(keys{k}) = cell2mat(cellfun(@(e) e.counts.(keys{k})(:)', events, 'UniformOutput', false));
end
end

function rd = add_other_types(rd, folder, files, opts)
pat = {'axo', 'cck', 'bistrat', 'ivy', 'quad'}; keys = {'axo', 'cck', 'bis', 'ivy', 'quad'};
for k = 1:numel(pat)
    hit = find(~cellfun(@isempty, strfind(lower(files), pat{k})), 1);
    if isempty(hit), continue; end
    [s, n] = read_binary_spikes(fullfile(folder, files{hit}));
    if isnan(n) && ~isempty(s), n = max(s(:, 1)) + 1; end
    s = s(s(:, 2) >= rd.onset + opts.rasterWindow(1) & s(:, 2) <= rd.onset + opts.rasterWindow(2), :);
    rd.rows.(keys{k}).ids = (0:n - 1)';
    rd.rows.(keys{k}).sid = s(:, 1);
    rd.rows.(keys{k}).st = s(:, 2) - rd.onset;
end
end

function [spk, n, total, others, dur] = read_spk_folder(label, folder)
files = dir(fullfile(folder, 'spk_*.dat'));
key = struct('pc', '', 'basket', '', 'mfa', '');
total = 0; tmax = 0; others = {};
for k = 1:numel(files)
    nm = lower(files(k).name);
    [~, nFile] = read_carlsim_spk(fullfile(folder, files(k).name), false);
    total = total + nFile;
    if ~isempty(strfind(nm, 'pyramidal')) && isempty(key.pc), key.pc = files(k).name;
    elseif ~isempty(strfind(nm, 'basket')) && isempty(strfind(nm, 'cck')) && isempty(key.basket), key.basket = files(k).name;
    elseif ~isempty(strfind(nm, 'mfa')) && isempty(key.mfa), key.mfa = files(k).name;
    else, others{end + 1} = files(k).name; %#ok<AGROW>
    end
end
cls = {'pc', 'basket', 'mfa'};
for k = 1:3
    if isempty(key.(cls{k})), error('%s: no %s spike file in %s', label, cls{k}, folder); end
    [s, n.(cls{k})] = read_binary_spikes(fullfile(folder, key.(cls{k})));
    u = unique(s, 'rows');
    if size(u, 1) < size(s, 1)
        warning('CA3:Duplicates', '%s: %s has %d repeated (neuron, time) rows; each is counted once.', ...
                label, key.(cls{k}), size(s, 1) - size(u, 1));
        s = u;
    end
    [~, idx] = sort(s(:, 2)); spk.(cls{k}) = s(idx, :);
    if ~isempty(s), tmax = max(tmax, max(s(:, 2))); end
end
dur = tmax + 1;
end

function net = analyse_cued_original(label, folder, opts, edges)
L = opts.originalLayout(:)';
P = (numel(L) - 1) / 2;
if P < 1 || P ~= round(P)
    error(['opts.originalLayout must be [assemSize cueEnd1..cueEndP asmEnd1..asmEndP], ' ...
           'e.g. [275 138 413 688 275 550 825] for three patterns.']);
end
cueEnd = L(2:1 + P); asmEnd = L(2 + P:end);
[spk, n, total, others, dur] = read_spk_folder(label, folder);
targets = cell(1, P); cues = cell(1, P); start = 0;
for p = 1:P
    targets{p} = (start:asmEnd(p) - 1)';
    cues{p} = (start:cueEnd(p) - 1)';
    if cueEnd(p) <= start || cueEnd(p) > asmEnd(p) || asmEnd(p) > n.pc
        error('%s: originalLayout pattern %d is not inside 0..%d.', label, p, n.pc - 1);
    end
    start = asmEnd(p);
end
binW = 5; be = 0:binW:dur + binW;
inAsm = false(n.pc, 1); inAsm(1:asmEnd(end)) = true;
hOut = bin_counts(window_spikes(spk.pc, ~inAsm, 0, dur + 1), be);
hOut = hOut(:)' / max(sum(~inAsm), 1);
tab = zeros(0, 3); stimEst = [];
for p = 1:P
    cm = false(n.pc, 1); cm(cues{p} + 1) = true;
    c = window_spikes(spk.pc, cm, 0, dur + 1);
    if isempty(c), continue; end
    h = bin_counts(c(:, 2), be);
    perCell = h / numel(cues{p});
    hot = find(h >= max(10, 0.2 * numel(cues{p})) & perCell >= 10 * hOut);
    if isempty(hot), continue; end
    br = [0 find(diff(hot) > 50 / binW) numel(hot)];
    for b = 1:numel(br) - 1
        t0 = be(hot(br(b) + 1)) - 10; t1 = be(hot(br(b + 1)) + 1) + 5;
        s = window_spikes(c, true(n.pc, 1), t0, t1);
        onset = t0 + cue_start(s(:, 2) - t0, numel(cues{p}), t1 - t0);
        if ~isfinite(onset), continue; end
        stimEst(end + 1) = cue_end(s(:, 2) - onset, numel(cues{p}), 200); %#ok<AGROW>
        tab(end + 1, :) = [NaN, p - 1, onset]; %#ok<AGROW>
    end
end
if isempty(tab), net = []; return; end
tab = sortrows(tab, 3);
for p = 0:P - 1
    k = find(tab(:, 2) == p);
    tab(k, 1) = (0:numel(k) - 1)';
end
stim = max(1, round(median(stimEst)));
span = stim + 210;
if size(tab, 1) > 1, span = max(stim + 20, min(diff(tab(:, 3)))); end
fprintf('%s: %d cue presentations found (pattern@onset ms): %s; cue length ~%d ms\n', label, size(tab, 1), ...
        strjoin(arrayfun(@(k) sprintf('P%d@%d', tab(k, 2) + 1, tab(k, 3)), 1:size(tab, 1), 'UniformOutput', false), ', '), stim);
perPattern = containers.Map('KeyType', 'char', 'ValueType', 'double');
[events, rd] = analyse_events(spk, n, targets, cues, tab, span, edges, opts, true, perPattern, NaN);
for e = 1:numel(events), events{e}.seed = -1; events{e}.folder = folder; end
if numel(opts.largeScaleReconPct) == numel(events)   % strict score per cue (Table 5)
    for e = 1:numel(events), events{e}.reconT = opts.largeScaleReconPct(events{e}.pattern + 1); end
end
net = struct('label', label, 'events', [], 'raster', [], 'isRest', false);
net.folder = folder; net.isFullScale = true;
net.n = n; net.totalNeurons = total; net.stim = stim; net.assemblySize = numel(targets{1});
net.cueOffset = 0; net.otherTypes = others; net.durationMs = dur;
if ~isempty(rd)
    rd.seed = -1;
    if opts.allTypesLargeScale, rd = add_other_types(rd, folder, others, opts); end
    net.raster = rd;
end
net.nRuns = 1;
net = finalize_network(net, events, edges, opts);
if numel(opts.largeScaleReconPct) == numel(events) && ~isempty(opts.largeScaleReconMeanPct)
    net.reconMeanLabel = opts.largeScaleReconMeanPct;
end
end

function net = analyse_rest_network(label, folder, opts)
net = struct('label', label, 'isRest', true, 'events', {{}}, 'nRuns', 0, 'nSeeds', 0);
net.folder = folder; net.isFullScale = true;
[spk, n, total, others, dur] = read_spk_folder(label, folder);
net.n = n; net.totalNeurons = total; net.durationMs = dur; net.otherTypes = others;
net.restRate.other_pc = size(spk.pc, 1) / (n.pc * dur / 1000);
net.restRate.basket = size(spk.basket, 1) / (n.basket * dur / 1000);
net.restRate.mfa = size(spk.mfa, 1) / (n.mfa * dur / 1000);
net.loadPct = NaN;
net.basketPer100 = 100 * n.basket / n.pc;
net.mfaPer100 = 100 * n.mfa / n.pc;
net.recon = NaN; net.offt = NaN; net.recr = NaN; net.pcc = NaN; net.pccCue = NaN;
net.reconT = NaN; net.recalled = NaN; net.offT = NaN; net.spec = [];
net.peak = struct('cued', NaN, 'uncued', NaN, 'other_pc', NaN, 'basket', NaN, 'mfa', NaN);
net.counts = struct('uncued', NaN, 'other_pc', NaN, 'basket', NaN, 'mfa', NaN);
net.stim = NaN;
t0 = opts.restRasterStartMs;
if t0 + opts.rasterWindow(2) > dur, t0 = max(0, dur - diff(opts.rasterWindow)) - opts.rasterWindow(1); end
rd.onset = t0; rd.pattern = opts.rasterPattern - 1; rd.seed = NaN;
rd.event = struct('recon', NaN, 'pcc', NaN, 'pccCue', NaN, 'uncued_recruited', NaN, 'other_pc_recruited', NaN, ...
                  'reconT', NaN, 'uncued_recalled', NaN, 'off_target', NaN);
rows = {'cued', 'uncued', 'other_asm', 'other_pc', 'basket', 'mfa'};
src = struct('cued', '', 'uncued', '', 'other_asm', '', 'other_pc', 'pc', 'basket', 'basket', 'mfa', 'mfa');
for k = 1:numel(rows)
    if isempty(src.(rows{k}))
        rd.rows.(rows{k}) = struct('ids', zeros(0, 1), 'sid', zeros(0, 1), 'st', zeros(0, 1));
    else
        g = src.(rows{k});
        s = window_spikes(spk.(g), true(n.(g), 1), t0 + opts.rasterWindow(1), t0 + opts.rasterWindow(2));
        rd.rows.(rows{k}) = struct('ids', (0:n.(g) - 1)', 'sid', s(:, 1), 'st', s(:, 2) - t0);
    end
end
net.raster = rd;
end

function [info, events, rd] = analyse_run(folder, metrics, edges, opts, wantRaster)
cfg = read_config(first_existing({fullfile(folder, 'config.txt'), fullfile(folder, 'config')}, false));
[n, names] = run_populations(folder, cfg, opts);
spk.pc = read_group_spikes(folder, names.pc, 'pc', 'partial', opts.spikeSource);
spk.basket = read_group_spikes(folder, names.basket, 'basket', 'partial', opts.spikeSource);
spk.mfa = read_group_spikes(folder, names.mfa, 'mfa', 'partial', opts.spikeSource);
grpN = struct('pc', n.pc, 'basket', n.basket, 'mfa', n.mfa);
g = fieldnames(spk);
for k = 1:numel(g)
    if ~isempty(spk.(g{k})) && max(spk.(g{k})(:, 1)) >= grpN.(g{k})
        error(['%s: neuron ID %d >= population %d. IDs must be 0-based and local to the group; ' ...
               'adjust READ_GROUP_SPIKES.'], g{k}, max(spk.(g{k})(:, 1)), grpN.(g{k}));
    end
end
targets = read_lists(first_existing({fullfile(folder, 'target_assemblies_train.txt'), fullfile(folder, 'target_assemblies_train')}));
cues = read_lists(first_existing({fullfile(folder, 'partial_cues_test.txt'), fullfile(folder, 'partial_cues_test')}));
[tm, defaulted] = run_timing(cfg);
if ~isempty(defaulted)
    warning('CA3:TimingDefaults', ['%s: config has no %s; using Figure 1 defaults (settle %g ms, cue %g ms, ' ...
            'gap %g ms, %g test repetition(s)). Check the cue-latency message below.'], folder, ...
            strjoin(defaulted, ', '), tm.settle, tm.stim, tm.isi, tm.reps);
end
stim = tm.stim;
span = stim + tm.isi;
P = numel(targets);
reps = tm.reps;
settle = tm.settle;
perPattern = containers.Map('KeyType', 'char', 'ValueType', 'double');
mmFile = fullfile(folder, 'memory_metrics.json');
if exist(mmFile, 'file') == 2
    mm = jsondecode(fileread(mmFile));
    if isfield(mm, 'per_pattern')
        pp = mm.per_pattern;
        if iscell(pp), pp = [pp{:}]; end
        for q = 1:numel(pp)
            rep = 0; if isfield(pp(q), 'repetition'), rep = pp(q).repetition; end
            if isfield(pp(q), 'reconstruction_pct') && ~isempty(pp(q).reconstruction_pct)
                perPattern(sprintf('%d_%d', rep, pp(q).pattern_index)) = pp(q).reconstruction_pct;
            end
        end
    end
end
runRecon = NaN;
if isfield(metrics, 'reconstruction_pct'), runRecon = metrics.reconstruction_pct; end
offset = opts.cueOnsetOffsetMs;
if ischar(offset)   % 'auto': align the onset to the cued PCs' first spikes (Figure 1 README, cue timing)
    lat0 = [];
    for r = 0:reps - 1
        for i = 0:P - 1
            on0 = settle + (r * P + i) * span;
            cm = false(n.pc, 1); cm(cues{i + 1} + 1) = true;
            c = window_spikes(spk.pc, cm, on0 - 20, on0 + span / 2);
            if ~isempty(c)
                st = cue_start(c(:, 2) - (on0 - 20), sum(cm), span / 2 + 20) - 20;
                if isfinite(st), lat0(end + 1) = st; end %#ok<AGROW>
            end
        end
    end
    if ~isempty(lat0), offset = floor(median(lat0)); else, offset = 0; end
end
tab = zeros(0, 3);
for r = 0:reps - 1
    for i = 0:P - 1
        tab(end + 1, :) = [r, i, settle + (r * P + i) * span + offset]; %#ok<AGROW>
    end
end
[events, rd] = analyse_events(spk, n, targets, cues, tab, span, edges, opts, wantRaster, perPattern, runRecon);
strict = read_strict(folder);
if ~isempty(strict)
    for e = 1:numel(events)
        key = sprintf('%d_%d', events{e}.repetition, events{e}.pattern);
        if isKey(strict, key), events{e}.reconT = strict(key); end
    end
end
info.n = n;
info.totalNeurons = n.pc + n.basket + n.mfa;
if isfield(metrics, 'total_neurons') && isfinite(metrics.total_neurons), info.totalNeurons = metrics.total_neurons; end
info.stim = stim;
info.assemblySize = numel(targets{1});
info.seed = -1; if isfield(metrics, 'seed'), info.seed = metrics.seed; end
info.cueOffset = offset;
info.spk = spk; info.cfg = cfg;
end

function [events, rd] = analyse_events(spk, n, targets, cues, tab, span, edges, opts, wantRaster, perPattern, runRecon)
pcc = opts.retrievalWindowMs;
resp = opts.responseWindow;
widthS = diff(edges) / 1000;
inAsm = false(n.pc, 1);
for t = 1:numel(targets), inAsm(targets{t} + 1) = true; end
events = {}; rd = [];
for e = 1:size(tab, 1)
        r = tab(e, 1); i = tab(e, 2); onset = tab(e, 3);
        cued = false(n.pc, 1); cued(cues{i + 1} + 1) = true;
        unc = false(n.pc, 1); unc(setdiff(targets{i + 1}, cues{i + 1}) + 1) = true;
        masks.cued = {'pc', cued};
        masks.uncued = {'pc', unc};
        masks.other_asm = {'pc', inAsm & ~cued & ~unc};
        masks.other_pc = {'pc', ~inAsm};
        masks.basket = {'basket', true(n.basket, 1)};
        masks.mfa = {'mfa', true(n.mfa, 1)};
        ev = struct('repetition', r, 'pattern', i, 'onset', onset);
        key = sprintf('%d_%d', r, i);
        if isKey(perPattern, key), ev.recon = perPattern(key); else, ev.recon = runRecon; end
        w = window_spikes(spk.pc, true(n.pc, 1), onset + pcc(1), onset + pcc(2));
        cnt = accumarray(w(:, 1) + 1, 1, [n.pc 1]);
        active = cnt > 0;
        stored = double(ismember((0:n.pc - 1)', targets{i + 1}));
        ev.pcc = pearson(double(active), stored);
        ev.pccCue = pearson(double(ismember((0:n.pc - 1)', cues{i + 1})), stored);
        ev.reconT = 100 * (ev.pcc - ev.pccCue) / (1 - ev.pccCue);       % NaN when no PC fires in the window
        ev.uncued_recalled = 100 * sum(active & unc) / max(sum(unc), 1);
        offMask = ~(cued | unc);                                          % every PC outside the cued assembly
        ev.off_target = 100 * sum(active & offMask) / max(sum(offMask), 1);
        ev.off_target_cells = sum(active & offMask);
        ev.spec = NaN(1, numel(targets) + 1);
        for q = 1:numel(targets)
            mq = false(n.pc, 1); mq(targets{q} + 1) = true;
            if q == i + 1, mq = unc; end
            ev.spec(q) = sum(active & mq) / max(sum(mq), 1);
        end
        ev.spec(end) = sum(active & ~inAsm) / max(sum(~inAsm), 1);
        if opts.keepSpikes, ev.cuedIds = cues{i + 1}(:); end              % make_figure3: stimulus cost
        for kk = {'cued', 'uncued', 'other_pc', 'basket', 'mfa'}
            k = kk{1}; grp = masks.(k){1}; mask = masks.(k){2}; ncell = sum(mask);
            s = window_spikes(spk.(grp), mask, onset + edges(1), onset + edges(end));
            ev.psth.(k) = bin_counts(s(:, 2) - onset, edges) ./ (max(ncell, 1) * widthS);
            if strcmp(k, 'cued'), continue; end
            a = window_spikes(spk.(grp), mask, onset + resp(1), onset + resp(2));
            b = window_spikes(spk.(grp), mask, onset - diff(resp), onset);
            [ids, ~, jj] = unique(a(:, 1));
            ev.counts.(k) = accumarray(jj(:), 1, [numel(ids) 1]);
            ev.part.(k) = 100 * numel(ids) / max(ncell, 1);
            ev.partPre.(k) = 100 * numel(unique(b(:, 1))) / max(ncell, 1);
        end
        for kk = {'uncued', 'other_pc'}
            k = kk{1}; grp = masks.(k){1}; mask = masks.(k){2};
            a = window_spikes(spk.(grp), mask, onset + pcc(1), onset + pcc(2));
            b = window_spikes(spk.(grp), mask, onset - diff(pcc), onset);
            ev.([k '_recruited']) = 100 * (numel(unique(a(:, 1))) - numel(unique(b(:, 1)))) / max(sum(mask), 1);
        end
        if wantRaster && r == 0 && i == opts.rasterPattern - 1
            rd.onset = onset; rd.pattern = i; rd.event = ev;
            for kk = {'cued', 'uncued', 'other_asm', 'other_pc', 'basket', 'mfa'}
                k = kk{1}; grp = masks.(k){1}; mask = masks.(k){2};
                s = window_spikes(spk.(grp), mask, onset + opts.rasterWindow(1), onset + opts.rasterWindow(2));
                rd.rows.(k).ids = find(mask) - 1;
                rd.rows.(k).sid = s(:, 1);
                rd.rows.(k).st = s(:, 2) - onset;
            end
        end
        c = window_spikes(spk.pc, cued, onset - 5, onset + span / 2);
        if isempty(c)
            ev.cueLatency = NaN; ev.cueLen = NaN;
        else
            [~, first] = unique(c(:, 1), 'first');
            ev.cueLatency = median(c(first, 2) - onset);
            ev.cueLen = cue_end(c(:, 2) - onset, sum(cued), span / 2);   % shading in A and B
        end
        events{end + 1} = ev; %#ok<AGROW>
end
end

function s = window_spikes(spk, mask, t0, t1)
if isempty(spk), s = zeros(0, 2); return; end
sel = spk(:, 2) >= t0 & spk(:, 2) < t1;
s = spk(sel, :);
s = s(mask(s(:, 1) + 1), :);
end

function c = bin_counts(t, edges)
c = zeros(1, numel(edges) - 1);
if isempty(t), return; end
t = t(t >= edges(1) & t <= edges(end));
idx = floor((t - edges(1)) / (edges(2) - edges(1))) + 1;
idx(idx > numel(c)) = numel(c);
c = accumarray(idx(:), 1, [numel(c) 1])';
end

function panel_a(fig, ov, rect, nets, cols, opts, S)
x0 = rect(1); y0 = rect(2); w = rect(3); h = rect(4);
hasExtra = any(cellfun(@(n) ~isempty(n.raster) && isfield(n.raster.rows, 'axo'), nets));
if hasExtra   % all eight cell types: the large-scale column shows its five other interneuron types
    S.rows.keys   = [S.rows.keys S.extra.keys];
    S.rows.labels = [S.rows.labels S.extra.labels];
    S.rows.colors = [S.rows.colors; S.extra.colors];
    S.rows.share  = [S.rows.share 0.085 * ones(1, numel(S.extra.keys))];
end
gap = 0.048; nN = numel(nets);
sw = (w - gap * (nN - 1)) / nN;
bandGap = 0.012;
scale = (1 - bandGap * (numel(S.rows.keys) - 1)) / sum(S.rows.share);
rngState = rng; rng(1);
for c = 1:nN
    net = nets{c}; rd = net.raster; stim = net.stim;
    ax = axes('Parent', fig, 'Position', [x0 + (c - 1) * (sw + gap) y0 sw h]);
    hold(ax, 'on');
    if ~net.isRest
        patch(ax, [0 stim stim 0], [0 0 1 1], S.cue, 'EdgeColor', 'none');
        rw = opts.retrievalWindowMs;
        patch(ax, [rw(1) rw(2) rw(2) rw(1)], [0 0 1 1], S.pcc, 'EdgeColor', 'none');
    end
    top = 1; noCueTop = NaN; noCueBottom = NaN;
    for k = 1:numel(S.rows.keys)
        key = S.rows.keys{k}; col = S.rows.colors(k, :);
        band = S.rows.share(k) * scale;
        absent = ~isfield(rd.rows, key);
        if absent, ids = zeros(0, 1); sid = zeros(0, 1); st = zeros(0, 1);
        else, ids = rd.rows.(key).ids; sid = rd.rows.(key).sid; st = rd.rows.(key).st; end
        shown = ids;
        if numel(ids) > opts.maxRasterRows
            p = randperm(numel(ids));
            shown = sort(ids(p(1:opts.maxRasterRows)));
        end
        if ~isempty(shown)
            [tf, loc] = ismember(sid, shown);
            if any(tf)
                ypos = top - band * (loc(tf) - 0.5) / numel(shown);
                ms = max(1.0, min(6.5, 160 / numel(shown)));
                scatter(ax, st(tf), ypos, ms * 2.2, col, 's', 'filled', 'MarkerEdgeColor', 'none');
            end
        end
        if numel(shown) == numel(ids)
            txt = fmt_thousands(numel(ids));
        else
            txt = sprintf('%d of %s', numel(shown), fmt_thousands(numel(ids)));
        end
        if absent
            txt = '';
            text(ax, mean(opts.rasterWindow), top - band / 2, 'not in model', 'HorizontalAlignment', 'center', ...
                 'FontSize', 6.5, 'FontAngle', 'italic', 'Color', S.muted, 'FontName', S.font);
        end
        if net.isRest && isempty(ids)
            txt = '';
            if isnan(noCueTop), noCueTop = top; end
            noCueBottom = top - band;
        end
        if opts.rasterCounts && numel(shown) < numel(ids)   % subsampled rows only, inside the plot at the right
            text(ax, opts.rasterWindow(2) - 0.01 * diff(opts.rasterWindow), top - band / 2, txt, ...
                 'HorizontalAlignment', 'right', 'FontSize', 6.5, 'FontAngle', 'italic', 'Color', S.muted, ...
                 'FontName', S.font, 'Clipping', 'off');
        end
        line(ax, opts.rasterWindow(1) - 0.012 * diff(opts.rasterWindow) * [1 1], ...
             [top - band + 0.003, top - 0.003], 'Color', col, 'LineWidth', 2.6, 'Clipping', 'off');
        if c == 1
            text(ax, opts.rasterWindow(1) - 0.04 * diff(opts.rasterWindow), top - band / 2, S.rows.labels{k}, ...
                 'HorizontalAlignment', 'right', 'FontSize', 7.5, 'Color', S.ink, 'FontName', S.font);
        end
        if any(strcmp(key, {'uncued', 'other_pc', 'mfa'})) && ~(strcmp(key, 'mfa') && ~hasExtra)
            line(ax, opts.rasterWindow, (top - band - bandGap / 2) * [1 1], 'Color', S.grid, 'LineWidth', 0.6);
        end
        top = top - band - bandGap;
    end
    style_axes(ax, S);
    set(ax, 'XLim', opts.rasterWindow, 'YLim', [0 1], 'YTick', [], 'YColor', 'w', 'Layer', 'top');
    if net.isRest
        xlabel(ax, sprintf('Time (ms) after t = %.3g s of rest', rd.onset / 1000));
        text(ax, mean(opts.rasterWindow), (noCueTop + noCueBottom) / 2, ...
             sprintf('resting activity\nno cue, no stored assemblies'), 'HorizontalAlignment', 'center', ...
             'FontSize', 7.5, 'FontAngle', 'italic', 'Color', S.muted, 'FontName', S.font);
    else
        xlabel(ax, 'Time after cue onset (ms)');
        line(ax, [rw(1) rw(2)], [1.015 1.015], 'Color', S.ink, 'LineWidth', 0.7, 'Clipping', 'off');
        line(ax, [rw(1) rw(1)], [1.005 1.025], 'Color', S.ink, 'LineWidth', 0.7, 'Clipping', 'off');
        line(ax, [rw(2) rw(2)], [1.005 1.025], 'Color', S.ink, 'LineWidth', 0.7, 'Clipping', 'off');
        text(ax, mean(rw), 1.04, 'response', 'FontSize', 6.5, 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', 'FontName', S.font, 'Color', S.ink);
    end
    pos = get(ax, 'Position');
    text(ov, pos(1), pos(2) + pos(4) + 0.042, sprintf('%s (N = %s)', net.disp, fmt_thousands(net.totalNeurons)), ...
         'FontSize', 9, 'FontWeight', 'bold', 'FontName', S.font, 'Color', S.ink);
    if net.synthetic
        text(ov, pos(1) + pos(3), pos(2) + pos(4) * 1.12, 'synthetic', 'HorizontalAlignment', 'right', ...
             'FontSize', 7, 'FontAngle', 'italic', 'Color', [0.82 0.20 0.18], 'FontName', S.font);
    end
    ev = rd.event;
    if net.isRest
        foot = sprintf('rest only (%.0f s recorded); no cue test\nmean rate: PC %.2f, Basket %.1f, MFA-O %.2f Hz', ...
                       net.durationMs / 1000, net.restRate.other_pc, net.restRate.basket, net.restRate.mfa);
    else
        rtxt = sprintf('reconstruction %.0f%% (PCC %.2f, cue alone %.2f)', ev.reconT, ev.pcc, ev.pccCue);
        foot = sprintf('%s\nuncued recalled %.0f%%  \\cdot  off-target PCs %.2f%%', rtxt, ev.uncued_recalled, ev.off_target);
    end
    if opts.showNotes
        text(ov, pos(1) + pos(3) / 2, pos(2) - 0.235 * pos(4), foot, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 7, 'Color', S.muted, ...
             'FontName', S.font);
    end
end
rng(rngState);
cue = nets(cellfun(@(n) ~n.isRest, nets));
counts = strjoin(cellfun(@(n) sprintf('%s %d', n.label, numel(n.events)), cue, 'UniformOutput', false), '; ');
pat = cue{1}.raster.pattern + 1;
shifts = strjoin(cellfun(@(n) sprintf('%s %g ms', n.label, n.cueOffset), cue, 'UniformOutput', false), '; ');
note(ov, x0 - 0.075, y0 - 0.097, sprintf(['Pattern %d cue, first test presentation and seed of each network; groups over %d cells ' ...
     'subsampled (right: shown/total). Shaded: cue; darker and bracket: response window %d-%d ms. Footer: reconstruction, ' ...
     'uncued cells recalled\nand off-target PCs in that window. Cue events: %s. Cue onset = config ' ...
     'timing + shift to the cued PCs'' first spikes: %s.'], ...
     pat, opts.maxRasterRows, opts.retrievalWindowMs(1), opts.retrievalWindowMs(2), counts, shifts), S);
end

function panel_b(fig, ov, rect, nets, cols, edges, S, rw)
x0 = rect(1); y0 = rect(2); w = rect(3); h = rect(4);
keys = S.cls.keys; nK = numel(keys); gx = 0.048;
sw = (w - gx * (nK - 1)) / nK;
centers = (edges(1:end-1) + edges(2:end)) / 2;
cueNets = find(cellfun(@(n) ~n.isRest, nets));
stim = round(median(cellfun(@(n) n.stim, nets(cueNets))));
for k = 1:nK
    key = keys{k};
    ax = axes('Parent', fig, 'Position', [x0 + (k - 1) * (sw + gx) y0 sw h]);
    hold(ax, 'on');
    ymax = 0;
    for j = 1:numel(nets)
        if nets{j}.isRest
            if isfield(nets{j}.restRate, key), ymax = max(ymax, nets{j}.restRate.(key)); end
            continue;
        end
        m = nets{j}.psthMean.(key); se = nets{j}.psthSem.(key);
        ymax = max(ymax, max(m + se));
    end
    ymax = max(ymax, eps) * 1.08;
    patch(ax, [0 stim stim 0], [0 0 ymax ymax], S.cue, 'EdgeColor', 'none');
    patch(ax, [rw(1) rw(2) rw(2) rw(1)], [0 0 ymax ymax], S.pcc, 'EdgeColor', 'none');
    for j = 1:numel(nets)
        if nets{j}.isRest
            if isfield(nets{j}.restRate, key)
                plot(ax, edges([1 end]), nets{j}.restRate.(key) * [1 1], '--', 'Color', cols(j, :), 'LineWidth', 1.4);
            end
            continue;
        end
        m = nets{j}.psthMean.(key); se = nets{j}.psthSem.(key);
        fill(ax, [centers fliplr(centers)], [max(m - se, 0) fliplr(m + se)], cols(j, :), ...
             'EdgeColor', 'none', 'FaceAlpha', 0.12);
        plot(ax, centers, m, S.netStyle{j}, 'Color', cols(j, :), 'LineWidth', 1.6);
    end
    style_axes(ax, S);
    set(ax, 'XLim', edges([1 end]), 'YLim', [0 ymax], 'XTick', edges(1):20:edges(end), 'Layer', 'top');
    try, ax.YAxis.Exponent = 0; catch, end   % no x10^n label over the title
    grid_y(ax, S);
    xlabel(ax, 'Time after cue (ms)', 'FontSize', 8);
    if k == 1, ylabel(ax, 'Rate (Hz per cell)'); end
    title(ax, S.cls.labels{k}, 'FontSize', 8.5, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
          'Position', [edges(1), ymax * 1.03], 'VerticalAlignment', 'bottom');
    pos = get(ax, 'Position');
    line(ov, [pos(1) pos(1)], [pos(2) pos(2) + pos(4)], 'Color', S.cls.colors(k, :), 'LineWidth', 2.6);
end
xl = x0 + 0.40; yl = y0 + h + 0.046;   % key in the title row of the panel, right of the title
for j = 1:numel(nets)
    lab = nets{j}.disp; ls = S.netStyle{j};
    if nets{j}.isRest, lab = [lab ' (resting rate)']; ls = '--'; end
    line(ov, [xl xl + 0.030], yl * [1 1], 'Color', cols(j, :), 'LineWidth', 2.0, 'LineStyle', ls);
    text(ov, xl + 0.036, yl, lab, 'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink);
    xl = xl + 0.140;
end
note(ov, x0 + 0.45, y0 - 0.068, sprintf(['Line: mean over cue events; band: \\pmSEM; marker: peak. Light blue: cue; ' ...
     'darker: response window. %d-ms bins.\nCued PCs are driven by the injected current; their trace shows the input ' ...
     'each network received.'], round(edges(2) - edges(1))), S);
end

function panel_c(fig, rect, nets, cols, S)
x0 = rect(1); y0 = rect(2); w = rect(3); h = rect(4);
nN = numel(nets);
nRows = 1; if isfield(S, 'panelCOffTarget') && S.panelCOffTarget, nRows = 2; end
gap = 0.040; hh = (h - gap * (nRows - 1)) / nRows;
specs = {'reconT', 'Reconstruction (%)', '%.1f';
         'offT', sprintf('Off-target PCs active\n(%% of PCs outside the assembly)'), '%.2f'};
rngState = rng; rng(0);
labels = cellfun(@(n) n.disp, nets, 'UniformOutput', false);
for r = 1:nRows
    ax = axes('Parent', fig, 'Position', [x0, y0 + (nRows - r) * (hh + gap), w, hh]);
    hold(ax, 'on');
    key = specs{r, 1};
    allv = []; meanTxt = repmat({''}, 1, nN);
    for j = 1:nN
        if nets{j}.isRest, continue; end
        v = nets{j}.(key); v = v(isfinite(v));
        allv = [allv v(:)']; %#ok<AGROW>
        jit = (rand(size(v)) - 0.5) * 0.30;
        scatter(ax, (j - 1) + jit, v, 20, cols(j, :), 'filled', 'MarkerEdgeColor', S.edge, 'LineWidth', 0.4);
        if ~isempty(v)
            line(ax, (j - 1) + [-0.27 0.27], mean(v) * [1 1], 'Color', S.ink, 'LineWidth', 1.8);
            mv = mean(v); if strcmp(key, 'reconT') && isfield(nets{j}, 'reconMeanLabel'), mv = nets{j}.reconMeanLabel; end
            meanTxt{j} = sprintf(specs{r, 3}, mv); %#ok<AGROW>   % written above the column (below)
        end
    end
    style_axes(ax, S);
    set(ax, 'XLim', [-0.5 nN - 0.5], 'XTick', 0:nN - 1);
    if strcmp(key, 'reconT')
        lo = 80; if ~isempty(allv), lo = min(80, 10 * floor(min(allv) / 10)); end
        set(ax, 'YLim', [lo 102], 'YTick', lo:10:100);
    else
        hi = 1; if ~isempty(allv), hi = max(1, 1.15 * max(allv)); end
        set(ax, 'YLim', [0 hi]);
    end
    ylr = get(ax, 'YLim');
    for j = 1:nN   % mean of each network, in one row above the columns (no overlap with the dots)
        text(ax, j - 1, ylr(2) + 0.02 * diff(ylr), meanTxt{j}, 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', 'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink, 'Clipping', 'off');
    end
    if r == nRows
        rng(rngState);
        set(ax, 'XTickLabel', {}, 'XTickLabelRotation', 0);
        for j = 1:nN
            lab = regexprep(labels{j}, '^s = ', '');
            if strcmpi(lab, 'Large-scale') || strcmpi(lab, 'Large scale'), lab = 'Large'; end
            text(ax, j - 1, ylr(1) - 0.05 * diff(ylr), lab, 'HorizontalAlignment', 'center', ...
                 'VerticalAlignment', 'top', 'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink, 'Clipping', 'off');
            text(ax, j - 1, ylr(1) - 0.15 * diff(ylr), fmt_thousands(nets{j}.totalNeurons), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 7.5, ...
                 'FontName', S.font, 'Color', S.muted, 'Clipping', 'off');
        end
        text(ax, (nN - 1) / 2, ylr(1) - 0.27 * diff(ylr), 'Network (number of neurons)', 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'top', 'FontSize', 8, 'FontName', S.font, 'Color', S.ink, 'Clipping', 'off');
    else
        set(ax, 'XTickLabel', {});
    end
    ylabel(ax, specs{r, 2});
    grid_y(ax, S);
    yl = get(ax, 'YLim');
    for j = 1:nN
        if nets{j}.isRest
            text(ax, j - 1, mean(yl), sprintf('rest only\nno cue test'), 'HorizontalAlignment', 'center', ...
                 'FontSize', 7.5, 'FontAngle', 'italic', 'Color', S.muted, 'FontName', S.font);
        end
    end
end
end

function panel_spec(fig, ov, rect, nets, S)
x0 = rect(1); y0 = rect(2); w = rect(3); h = rect(4);
nN = numel(nets);
if nN <= 2, nc = nN; else, nc = 2; end
nr = ceil(nN / nc);
gx = 0.060; gy = 0.075;
sw = (w - gx * (nc - 1)) / nc; sh = (h - gy * (nr - 1)) / nr;
fp = get(fig, 'Position'); aspect = fp(3) / fp(4);
shape = [3 4];
for c = 1:nN
    if ~nets{c}.isRest && ~isempty(nets{c}.spec), shape = size(nets{c}.spec); break; end
end
shMax = sw * aspect * shape(1) / shape(2);
if sh > shMax
    y0 = y0 + (h - (shMax * nr + gy * (nr - 1))) / 2;
    sh = shMax;
end
for c = 1:nN
    net = nets{c};
    row = ceil(c / nc); colI = c - (row - 1) * nc;
    ax = axes('Parent', fig, 'Position', [x0 + (colI - 1) * (sw + gx), y0 + (nr - row) * (sh + gy), sw, sh]);
    hold(ax, 'on');
    M = net.spec;
    if net.isRest || isempty(M)
        set(ax, 'Visible', 'off');
        text(ax, 0.5, 0.5, sprintf('rest only\nno cue test'), 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
             'FontSize', 7.5, 'FontAngle', 'italic', 'Color', S.muted, 'FontName', S.font);
    else
        [P, Q] = size(M);
        for i = 1:P
            for j = 1:Q
                v = M(i, j);
                if isfinite(v)
                    a = 0.06 + 0.84 * min(max(v, 0), 1);
                    fc = (1 - a) * [1 1 1] + a * net.color;
                    if all(net.color == 0), fc = (1 - a) * [1 1 1] + a * [0.25 0.25 0.25]; end
                    lum = 0.299 * fc(1) + 0.587 * fc(2) + 0.114 * fc(3);
                    if lum < 0.55, tc = [1 1 1]; else, tc = S.ink; end
                    txt = sprintf('%.2f', v);
                    if v == 0, txt = '0'; tc = S.muted; end
                else
                    fc = [0.95 0.95 0.95]; tc = S.muted; txt = 'n/a';
                end
                rectangle(ax, 'Position', [j - 0.5, i - 0.5, 1, 1], 'FaceColor', fc, 'EdgeColor', 'w', 'LineWidth', 1.2);
                text(ax, j, i, txt, 'HorizontalAlignment', 'center', 'FontSize', 7, 'FontName', S.font, 'Color', tc);
            end
        end
        for i = 1:min(P, Q)   % outline the cued assembly (drawn last so the other cells do not cover it)
            line(ax, i + 0.5 * [-1 1 1 -1 -1], i + 0.5 * [-1 -1 1 1 -1], 'Color', S.ink, 'LineWidth', 1.0);
        end
        xl = [arrayfun(@(k) sprintf('A%d', k), 1:P, 'UniformOutput', false) {'Other'}];
        yl = arrayfun(@(k) sprintf('Cue A%d', k), 1:P, 'UniformOutput', false);
        set(ax, 'YDir', 'reverse', 'XLim', [0.5 Q + 0.5], 'YLim', [0.5 P + 0.5], 'XTick', 1:Q, 'YTick', 1:P, ...
            'XTickLabel', xl, 'YTickLabel', yl, 'TickLength', [0 0], 'FontName', S.font, 'FontSize', 7, ...
            'XColor', S.ink, 'YColor', S.ink, 'Box', 'off', 'Color', 'none');
    end
    pos = get(ax, 'Position');
    text(ov, pos(1), pos(2) + pos(4) + 0.012, sprintf('%s (N = %s)', net.disp, fmt_thousands(net.totalNeurons)), ...
         'FontSize', 8, 'FontWeight', 'bold', 'FontName', S.font, 'Color', S.ink);
end
text(ov, x0 + w / 2, y0 - 0.040, 'Fraction of cells firing in the response window', 'HorizontalAlignment', 'center', ...
     'FontSize', 7.5, 'FontName', S.font, 'Color', S.ink);
end

function write_fingerprint(out, nets)
rows = fingerprint_rows();
R = size(rows, 1); C = numel(nets);
fid = fopen([out '_fingerprint.csv'], 'w');
fprintf(fid, 'section,measure');
for j = 1:C, fprintf(fid, ',"%s (N = %d)"', nets{j}.label, round(nets{j}.totalNeurons)); end
fprintf(fid, '\n');
for i = 1:R
    fprintf(fid, '%s,"%s"', rows{i, 1}, rows{i, 2});
    for j = 1:C
        try
            v = rows{i, 3}(nets{j});
            if isempty(v), v = NaN; end
        catch
            v = NaN;
        end
        if isfinite(v), fprintf(fid, ',%.6g', v); else, fprintf(fid, ','); end
    end
    fprintf(fid, '\n');
end
fclose(fid);
end

function vals = panel_d(fig, ov, rect, nets, cols, S)
rows = fingerprint_rows();
R = size(rows, 1); C = numel(nets);
vals = zeros(R, C);
for i = 1:R
    for j = 1:C
        try
            v = rows{i, 3}(nets{j});
            if isempty(v), v = NaN; end
            vals(i, j) = v;
        catch
            vals(i, j) = NaN;   % not defined for this network (e.g. no cue test)
        end
    end
end
ranks = 0.5 * ones(R, C);
for i = 1:R
    v = round(vals(i, :) * 1e6) / 1e6;
    ok = isfinite(v);
    if sum(ok) > 1 && max(v(ok)) > min(v(ok))
        ranks(i, ok) = (average_rank(v(ok)) - 1) / max(sum(ok) - 1, 1);   % ties share a shade
    end
end
ax = axes('Parent', fig, 'Position', rect);
rgb = ind2rgb_compat(ranks, S.rank);
if strcmp(S.tableColor, 'network')
    for i = 1:R
        for j = 1:C
            a = 0.14 + 0.56 * ranks(i, j);
            rgb(i, j, :) = reshape((1 - a) * [1 1 1] + a * cols(j, :), 1, 1, 3);
        end
    end
end
for i = 1:R
    for j = 1:C
        if ~isfinite(vals(i, j)), rgb(i, j, :) = reshape([0.95 0.95 0.95], 1, 1, 3); end
    end
end
image(ax, 1:C, 1:R, rgb);
hold(ax, 'on');
for i = 1:R
    for j = 1:C
        lum = 0.299 * rgb(i, j, 1) + 0.587 * rgb(i, j, 2) + 0.114 * rgb(i, j, 3);
        if lum < 0.55, tc = [1 1 1]; else, tc = S.ink; end
        if ~isfinite(vals(i, j)), vt = 'n/a'; tc = S.muted;
        elseif strcmp(rows{i, 4}, '%d'), vt = fmt_thousands(vals(i, j));
        else, vt = sprintf(rows{i, 4}, vals(i, j)); end
        text(ax, j, i, vt, 'HorizontalAlignment', 'center', ...
             'FontSize', 7.5, 'FontName', S.font, 'Color', tc);
    end
end
for j = 1.5:1:C, line(ax, [j j], [0.5 R + 0.5], 'Color', 'w', 'LineWidth', 1.0); end
secs = rows(:, 1); starts = [1; find(~strcmp(secs(2:end), secs(1:end-1))) + 1]; ends = [starts(2:end) - 1; R];
for s = 1:numel(starts)
    if s > 1, line(ax, [0.5 C + 0.5], (starts(s) - 0.5) * [1 1], 'Color', 'w', 'LineWidth', 2.5); end
    line(ax, (C + 0.58) * [1 1], [starts(s) - 0.38, ends(s) + 0.38], 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0, 'Clipping', 'off');
    text(ax, C + 0.68, (starts(s) + ends(s)) / 2, secs{starts(s)}, 'Rotation', -90, 'FontSize', 7, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', S.muted, 'FontName', S.font);
end
set(ax, 'YDir', 'reverse', 'XLim', [0.5 C + 0.5], 'YLim', [0.5 R + 0.5], 'XAxisLocation', 'top', ...
    'XTick', 1:C, 'XTickLabel', cellfun(@(n) n.label, nets, 'UniformOutput', false), ...
    'YTick', 1:R, 'YTickLabel', rows(:, 2), 'TickLength', [0 0], 'FontName', S.font, 'FontSize', 7.5, ...
    'XColor', S.ink, 'YColor', S.ink, 'Box', 'off', 'Color', 'none');
pos = get(ax, 'Position'); cw = pos(3) / C;
for j = 1:C
    rectangle(ov, 'Position', [pos(1) + (j - 1) * cw + 0.05 * cw, pos(2) + pos(4) + 0.021, 0.9 * cw, 0.006], ...
              'FaceColor', cols(j, :), 'EdgeColor', S.edge, 'LineWidth', 0.4);
end
end

function rows = fingerprint_rows()
rows = {
 'Size',        'Neurons',                         @(n) n.totalNeurons,                       '%s';
 'Size',        'Pyramidal cells',                 @(n) n.n.pc,                               '%s';
 'Size',        'Memory load (%)',                 @(n) n.loadPct,                            '%.2g';
 'Composition', 'Basket per 100 PCs',              @(n) n.basketPer100,                       '%.2g';
 'Composition', 'MFA-O per 100 PCs',               @(n) n.mfaPer100,                          '%.2g';
 'Recall',      'Reconstruction (%)',              @(n) mean(n.reconT(isfinite(n.reconT))),   '%.0f';
 'Recall',      'PCC with stored assembly',        @(n) mean(n.pcc(isfinite(n.pcc))),         '%.2f';
 'Recall',      'PCC of the cue alone',            @(n) mean(n.pccCue(isfinite(n.pccCue))),   '%.2f';
 'Recall',      'Uncued cells recalled (%)',       @(n) mean(n.recalled),                     '%.0f';
 'Recall',      'Off-target PCs active (%)',       @(n) mean(n.offT),                         '%.2f';
 'Firing',      'Basket spikes / responding cell', @(n) mean(n.counts.basket),                '%.1f';
 'Firing',      'MFA-O cells firing (%)',          @(n) mean(cellfun(@(e) e.part.mfa, n.events)), '%.0f'};
rows{1, 4} = '%d'; rows{2, 4} = '%d';
end

function runs = find_runs(folder, assemblySize)
runs = struct('folder', {}, 'metrics', {}, 'seed', {});
own = {fullfile(folder, 'config.txt'), fullfile(folder, 'config')};
own = own(cellfun(@(p) exist(p, 'file') == 2, own));
if ~isempty(own)
    cfgFiles = own(1);            % the selected folder is itself a run folder: use only it
elseif ~isempty(first_existing({fullfile(folder, 'target_assemblies_train.txt'), ...
                                fullfile(folder, 'target_assemblies_train')}, false))
    cfgFiles = {fullfile(folder, 'config')};   % run folder without a config file (defaults apply)
else
    cfgFiles = [find_files(folder, 'config.txt') find_files(folder, 'config')];
end
seen = {};
for k = 1:numel(cfgFiles)
    f = fileparts(cfgFiles{k});
    if any(strcmp(seen, f)), continue; end
    seen{end + 1} = f; %#ok<AGROW>
    mfile = fullfile(f, 'experiment_metrics.json');
    if exist(mfile, 'file') == 2
        m = jsondecode(fileread(mfile));
        if ~isfield(m, 'optimization_stage') || ~strcmp(m.optimization_stage, 'PATTERN'), continue; end
        if ~isempty(assemblySize) && isfield(m, 'assembly_size') && m.assembly_size ~= assemblySize, continue; end
    else
        if isempty(first_existing({fullfile(f, 'target_assemblies_train.txt'), fullfile(f, 'target_assemblies_train')}, false))
            continue;
        end
        cfg = read_config(cfgFiles{k});
        if ~isempty(assemblySize) && isfield(cfg, 'assembly_size') && str2double(cfg.assembly_size) ~= assemblySize, continue; end
        m = struct('total_neurons', NaN);   % filled from the population sizes in analyse_run
        if isfield(cfg, 'rand_seed'), m.seed = str2double(cfg.rand_seed); end
    end
    seed = 0; if isfield(m, 'seed'), seed = m.seed; end
    runs(end + 1) = struct('folder', f, 'metrics', m, 'seed', seed); %#ok<AGROW>
end
if ~isempty(runs)
    [~, o] = sort([runs.seed]); runs = runs(o);
end
end

function p = first_existing(paths, required)
if nargin < 2, required = true; end
p = '';
for k = 1:numel(paths)
    if exist(paths{k}, 'file') == 2, p = paths{k}; return; end
end
if required, error('None of these files exist: %s', strjoin(paths, ', ')); end
end

function files = find_files(folder, name)
files = {};
d = dir(folder);
for k = 1:numel(d)
    if any(strcmp(d(k).name, {'.', '..'})), continue; end
    p = fullfile(folder, d(k).name);
    if d(k).isdir
        files = [files find_files(p, name)]; %#ok<AGROW>
    elseif strcmp(d(k).name, name)
        files{end + 1} = p; %#ok<AGROW>
    end
end
end

function cfg = read_config(path)
cfg = struct();
if isempty(path) || exist(path, 'file') ~= 2, return; end
fid = fopen(path, 'r');
while true
    ln = fgetl(fid);
    if ~ischar(ln), break; end
    ln = strtrim(ln);
    if isempty(ln) || ln(1) == '#', continue; end
    sp = find(isspace(ln), 1);
    if isempty(sp), continue; end
    cfg.(matlab.lang.makeValidName(ln(1:sp - 1))) = strtrim(ln(sp + 1:end));
end
fclose(fid);
end

function gi = group_index(cfg)
gi = struct('pc', [], 'basket', [], 'mfa', []);
g = 0;
while isfield(cfg, sprintf('group_name_%d', g))
    nm = lower(cfg.(sprintf('group_name_%d', g)));
    if isempty(gi.pc) && ~isempty(strfind(nm, 'pyramidal')), gi.pc = g; end
    if isempty(gi.basket) && ~isempty(strfind(nm, 'basket')) && isempty(strfind(nm, 'cck')), gi.basket = g; end
    if isempty(gi.mfa) && ~isempty(strfind(nm, 'mfa')), gi.mfa = g; end
    g = g + 1;
end
if isempty(gi.pc) || isempty(gi.basket) || isempty(gi.mfa)
    error('Could not find Pyramidal / Basket / MFA groups in config.txt');
end
end

function L = read_lists(path)
L = {};
fid = fopen(path, 'r');
while true
    ln = fgetl(fid);
    if ~ischar(ln), break; end
    if isempty(strtrim(ln)), continue; end
    L{end + 1} = sscanf(ln, '%d')'; %#ok<AGROW>
end
fclose(fid);
end

function [n, names, src] = run_populations(folder, cfg, opts)
names = struct('pc', 'Pyramidal', 'basket', 'Basket', 'mfa', 'MFA_ORDEN');   % Figure 1 defaults
keys = {'pc', 'basket', 'mfa'};
if isfield(cfg, 'group_name_0')
    try
        gi = group_index(cfg);
        for k = 1:3, names.(keys{k}) = cfg.(sprintf('group_name_%d', gi.(keys{k}))); end
    catch
        gi = struct('pc', 0, 'basket', 1, 'mfa', 2);
    end
else
    gi = struct('pc', 0, 'basket', 1, 'mfa', 2);
end
if isfield(opts, 'populationSizes') && ~isempty(opts.populationSizes)
    v = opts.populationSizes; n = struct('pc', v(1), 'basket', v(2), 'mfa', v(3)); src = 'opts.populationSizes'; return;
end
if all(isfield(cfg, {sprintf('n_%d', gi.pc), sprintf('n_%d', gi.basket), sprintf('n_%d', gi.mfa)}))
    for k = 1:3, n.(keys{k}) = str2double(cfg.(sprintf('n_%d', gi.(keys{k})))); end
    src = 'config'; return;
end
short = struct('pc', 'p', 'basket', 'b', 'mfa', 'o');
ok = true;
for k = 1:3
    f = first_existing({fullfile(folder, sprintf('spike_%s_partial.dat', short.(keys{k}))), ...
                        fullfile(folder, 'dat_files', sprintf('spike_%s_partial.dat', short.(keys{k}))), ...
                        fullfile(folder, sprintf('spike_%s_partial.dat', safe_stem(names.(keys{k})))), ...
                        fullfile(folder, 'dat_files', sprintf('spike_%s_partial.dat', safe_stem(names.(keys{k}))))}, false);
    if isempty(f), ok = false; break; end
    [~, nn] = read_carlsim_spk(f, false);
    if ~isfinite(nn), ok = false; break; end
    n.(keys{k}) = nn;
end
if ok, src = 'spike-file headers'; return; end
snap = first_existing({fullfile(folder, 'network_final.dat'), fullfile(folder, 'network_pres_0.dat'), ...
                       fullfile(folder, 'dat_files', 'network_final.dat'), ...
                       fullfile(folder, 'dat_files', 'network_pres_0.dat')}, false);
if ~isempty(snap) && (exist('SimulationReader', 'class') == 8 || exist('SimulationReader', 'file') == 2)
    SR = SimulationReader(snap, true);
    gs = arrayfun(@(g) prod(g.grid3D), SR.groups);
    if numel(gs) == 3
        n = struct('pc', gs(1), 'basket', gs(2), 'mfa', gs(3)); src = snap; return;
    end
end
error(['%s: cannot find the population sizes. config has none of n_0/n_1/n_2 (keys found: %s), the spike ' ...
       'files have no size header, and no network_final.dat could be read. Set opts.populationSizes = ' ...
       '[nPyramidal nBasket nMFA] in run_figure2_network_size.m.'], folder, strjoin(fieldnames(cfg)', ', '));
end

function [tm, defaulted] = run_timing(cfg)
def = struct('pattern_settle_duration', 1000, 'stim_duration', 20, 'num_spikes', 20, 'step_duration', 1, ...
             'inter_stim_interval', 210, 'max_presentation_test', 1);
f = fieldnames(def); v = struct(); defaulted = {};
for k = 1:numel(f)
    if isfield(cfg, f{k}) && isfinite(str2double(cfg.(f{k})))
        v.(f{k}) = str2double(cfg.(f{k}));
    else
        v.(f{k}) = def.(f{k}); defaulted{end + 1} = f{k}; %#ok<AGROW>
    end
end
tm.settle = v.pattern_settle_duration;
if isfield(cfg, 'memory_startup_duration_ms') && isfinite(str2double(cfg.memory_startup_duration_ms))
    tm.settle = tm.settle + str2double(cfg.memory_startup_duration_ms);
end
tm.stim = v.num_spikes * floor(floor(v.stim_duration / v.num_spikes) / v.step_duration) * v.step_duration;
tm.isi = v.inter_stim_interval;
tm.reps = v.max_presentation_test;
end

function ms = stimulus_ms(cfg)
sp = str2double(cfg.num_spikes); step = str2double(cfg.step_duration);
ms = sp * floor(floor(str2double(cfg.stim_duration) / sp) / step) * step;
end

function s = safe_stem(name)
s = name;
s(~(isstrprop(s, 'alphanum') | s == '_' | s == '-')) = '_';
if isempty(s), s = 'group'; end
end

function tf = has_marker(folder)
tf = false;
p = folder;
for k = 1:6
    if exist(fullfile(p, 'SYNTHETIC_PREVIEW_DATA'), 'file') == 2, tf = true; return; end
    q = fileparts(p);
    if isempty(q) || strcmp(q, p), return; end
    p = q;
end
end

function t = cue_start(tRel, nCell, tMax)
e = 0:1:max(ceil(tMax), 1);
h = bin_counts(tRel, e) / max(nCell, 1);
hf = conv(h, ones(1, 3) / 3);
hf = hf(3:end);                       % hf(k) = mean of h(k:k+2)
hf(end + 1:numel(h)) = 0;
k = find(h >= 0.1 & hf(1:numel(h)) >= 0.15, 1);
if isempty(k), t = NaN; else, t = e(k); end
end

function L = cue_end(tRel, nCell, tMax)
e = -5:1:max(tMax, 1);
h = bin_counts(tRel, e);
hs = conv(h, ones(1, 3), 'same') / (3 * max(nCell, 1));
on = find(hs >= 0.1);
if isempty(on), L = NaN; return; end
k = on(1);
while k < numel(hs) && hs(k + 1) >= 0.1, k = k + 1; end
L = e(k + 1);
end

function v = q10(x)
x = sort(x(:)); v = x(max(1, ceil(0.1 * numel(x))));
end

function v = q90(x)
x = sort(x(:)); v = x(max(1, ceil(0.9 * numel(x))));
end

function r = pearson(a, b)
a = a(:) - mean(a); b = b(:) - mean(b);
d = sqrt(sum(a .^ 2) * sum(b .^ 2));
if d == 0, r = NaN; else, r = sum(a .* b) / d; end
end

function r = average_rank(v)
[s, o] = sort(v);
r = zeros(size(v)); k = 1;
while k <= numel(s)
    j = k;
    while j < numel(s) && s(j + 1) == s(k), j = j + 1; end
    r(o(k:j)) = (k + j) / 2;
    k = j + 1;
end
end

function rgb = ind2rgb_compat(x, cmap)
idx = 1 + round(x * (size(cmap, 1) - 1));
rgb = zeros([size(x) 3]);
for c = 1:3
    ch = cmap(:, c); rgb(:, :, c) = reshape(ch(idx), size(x));
end
end

function cmap = interp_cmap(hexes, n)
pts = cell2mat(cellfun(@hex2rgb, hexes(:), 'UniformOutput', false));
xi = linspace(0, 1, size(pts, 1));
cmap = [interp1(xi, pts(:, 1), linspace(0, 1, n))' interp1(xi, pts(:, 2), linspace(0, 1, n))' ...
        interp1(xi, pts(:, 3), linspace(0, 1, n))'];
end

function rgb = hex2rgb(h)
h = strrep(h, '#', '');
rgb = [hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))] / 255;
end

function s = fmt_thousands(x)
s = sprintf('%d', round(x));
k = numel(s) - 3;
while k > 0
    s = [s(1:k) ',' s(k + 1:end)]; k = k - 3;
end
end

function h = gobjects_compat(n)
if exist('gobjects', 'builtin') || exist('gobjects', 'file')
    h = gobjects(1, n);
else
    h = zeros(1, n);
end
end

function style_axes(ax, S)
set(ax, 'Color', 'none', 'FontName', S.font, 'FontSize', 8, 'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.7, ...
    'XColor', [0.2 0.2 0.2], 'YColor', [0.2 0.2 0.2], 'TickLength', [0.012 0.012]);
end

function grid_y(ax, S)
set(ax, 'YGrid', 'on', 'XGrid', 'off', 'GridColor', S.grid, 'GridAlpha', 1);
end

function panel_frame(ov, r, letter, ttl, S)
if isfield(S, 'frames') && S.frames, rectangle(ov, 'Position', [r(1) r(2) r(3) - r(1) r(4) - r(2)], 'EdgeColor', S.frame, 'LineWidth', 0.8); end
text(ov, r(1) + 0.009, r(4) - 0.007, letter, 'FontSize', 15, 'FontWeight', 'bold', 'VerticalAlignment', 'top', ...
     'FontName', S.font, 'Color', S.ink);
text(ov, r(1) + 0.033, r(4) - 0.010, ttl, 'FontSize', 11, 'FontWeight', 'bold', 'VerticalAlignment', 'top', ...
     'FontName', S.font, 'Color', S.ink);
end

function note(ov, x, y, txt, S)
if ~S.showNotes, return; end
text(ov, x, y, txt, 'FontSize', 7, 'Color', S.muted, 'FontName', S.font, 'VerticalAlignment', 'bottom');
end

function write_events(out, nets)
fid = fopen([out '_events.csv'], 'w');
fprintf(fid, ['network,seed,repetition,pattern,onset_ms,reconstruction_pct,pcc,pcc_cue_alone,uncued_recalled_pct,' ...
              'off_target_pct,off_target_cells,reconstruction_pct_memory_metrics,participation_uncued_pct,' ...
              'participation_other_pc_pct,participation_basket_pct,participation_mfa_pct\n']);
for k = 1:numel(nets)
    for e = 1:numel(nets{k}.events)
        ev = nets{k}.events{e};
        fprintf(fid, '%s,%d,%d,%d,%g,%.3f,%.4f,%.4f,%.3f,%.4f,%d,%.3f,%.3f,%.3f,%.3f,%.3f\n', nets{k}.label, ev.seed, ...
                ev.repetition, ev.pattern + 1, ev.onset, ev.reconT, ev.pcc, ev.pccCue, ev.uncued_recalled, ev.off_target, ...
                ev.off_target_cells, ev.recon, ev.part.uncued, ev.part.other_pc, ev.part.basket, ev.part.mfa);
    end
end
fclose(fid);
end

function M = read_strict(folder)
M = containers.Map('KeyType', 'char', 'ValueType', 'double');
f = fullfile(folder, 'memory_per_pattern.csv');
if exist(f, 'file') ~= 2, return; end
L = strsplit(strtrim(fileread(f)), sprintf('\n'));
if numel(L) < 2, return; end
h = strtrim(strsplit(L{1}, ',', 'CollapseDelimiters', false));
ir = find(strcmp(h, 'repetition')); ip = find(strcmp(h, 'pattern_index'));
ia = find(strcmp(h, 'reconstruction_pct')); it = find(strcmp(h, 'target_reconstruction_pct'));
if isempty(ir) || isempty(ip) || isempty(ia), return; end
for i = 2:numel(L)
    c = strsplit(strtrim(L{i}), ',', 'CollapseDelimiters', false);
    if numel(c) < numel(h), continue; end
    a = str2double(c{ia}); t = a;
    if ~isempty(it), t = str2double(c{it}); end
    v = min(a, t); if isnan(a), v = t; elseif isnan(t), v = a; end
    M(sprintf('%d_%d', str2double(c{ir}), str2double(c{ip}))) = v;
end
end
