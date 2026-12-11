function run_figure2_network_size(folders)
%RUN_FIGURE2_NETWORK_SIZE Figure 3: retrieval across network sizes.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

here = fileparts(mfilename('fullpath'));
addpath(here);
if nargin < 1, folders = {}; end
[labels, folders] = collect_networks(folders);

opts = struct();
opts.networks = [labels(:) folders(:)];
outDir = fullfile(here, 'figure2_outputs');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
opts.out = fullfile(outDir, 'Figure_2_network_size');

opts.retrievalWindowMs = [10 20];  % response window after cue onset (second half of the 20-ms cue, as in the Methods)
opts.cueOnsetOffsetMs  = 0;        % 0 = cue onsets from the config timing, exactly as memory_metrics.py (Methods).
opts.rasterPattern     = 3;        % pattern shown in panel A
opts.spikeSource       = 'auto';   % binary .dat first, text spikes otherwise
opts.restRasterStartMs = 60000;    % where a rest-only large-scale raster starts
opts.originalLayout    = [275 138 413 688 275 550 825];  % Large scale: [assemSize cueEnd1..3 asmEnd1..3], as
opts.cueLengthMs       = 20;       % cue shading (ms): the cue of the Methods lasts 20 ms in every network; [] = measured
opts.fingerprintPanel  = false;    % false = panel D shows assembly specificity, the fingerprint goes to a CSV table
opts.tableColor        = 'network';% fingerprint panel only: 'network' | 'blue' | 'gray' | 'purple' | 'orange'
opts.rasterCounts      = true;     % 'n of N' on every subsampled raster row in A
opts.showNotes         = false;    % true = gray explanatory text under the panels

make_figure2(opts);
fprintf('Figure saved as %s.png / .pdf / .svg\n', opts.out);
end

function [labels, folders, scales] = collect_networks(folders)
names   = {'0.0001', '0.001', '0.01', 'Large scale'};
scaleOf = [1e-4 1e-3 1e-2 1];
optional = [false true true false];
prompts = {'Select the 0.0001 network: one condition folder of the paper run (e.g. .../paper/trial_00124/p3_a20_c10_t50) or a single run folder', ...
           'Select the 0.001 network folder (Cancel = not run yet, leave it out)', ...
           'Select the 0.01 network folder (Cancel = not run yet, leave it out)', ...
           'Select the LARGE-SCALE network folder (the spk_CA3_*.dat files of the partial-cue test)'};
if nargin < 1 || isempty(folders), folders = {'', '', '', ''}; end
if numel(folders) ~= 4, error('Give exactly four entries: 0.0001, 0.001, 0.01, Large scale (use ''skip'' to leave one out).'); end
labels = {}; kept = {}; scales = [];
for k = 1:4
    f = folders{k};
    if strcmpi(f, 'skip')
        if ~optional(k), error('The %s network cannot be skipped.', names{k}); end
        fprintf('%-12s left out\n', [names{k} ':']);
        continue;
    end
    if isempty(f)
        f = pick_folder(prompts{k}, optional(k));
        if isempty(f)
            fprintf('%-12s left out (no folder chosen)\n', [names{k} ':']);
            continue;
        end
    end
    lab = names{k}; sc = scaleOf(k);
    if k < 4
        f = resolve_run(f, names{k});
        same = find(strcmp(kept, f), 1);
        if ~isempty(same)
            lab = sprintf('%s (placeholder)', labels{same}); sc = scales(same);
            warning('CA3:Placeholder', ['%s: same folder as the %s network. It is drawn as "%s"; replace it with the ' ...
                    'real %s run before the figure is used.'], names{k}, labels{same}, lab, names{k});
        end
    else
        check_original(f);
    end
    labels{end + 1} = lab; kept{end + 1} = f; scales(end + 1) = sc; %#ok<AGROW>
    fprintf('%-12s %s\n', [lab ':'], f);
end
folders = kept;
end

function f = pick_folder(prompt, optional)
f = 0;
try
    f = uigetdir(pwd, prompt);
catch
    f = 0;   % no display (e.g. batch mode): fall back to typing the path
    fprintf('%s\n', prompt);
    f = input('Folder path (empty = leave out): ', 's');
end
if isequal(f, 0) || isempty(f)
    if optional, f = ''; return; end
    error('Folder selection cancelled. No figure was created.');
end
end

function folder = resolve_run(folder, label)
if exist(folder, 'dir') ~= 7, error('%s: folder not found:\n  %s', label, folder); end
d = dir(fullfile(folder, 'p*_a*_c*_t*'));
d = d([d.isdir]);
if numel(d) > 1
    error(['%s: this folder holds %d conditions of the paper run (%s, ...).\nSelect ONE of them, e.g. the baseline ' ...
           'p3_a20_c10_t50, otherwise different cue sizes and pattern numbers would be mixed.'], label, numel(d), d(1).name);
end
if is_run(folder), return; end
if is_run(fullfile(folder, 'trained'))
    folder = fullfile(folder, 'trained');
    return;
end
if has_run_below(folder, 4), return; end
error(['%s: no run found in\n  %s\nSelect a run folder (config.txt and the partial-cue spike files), a parent folder ' ...
       'with a "trained" subfolder, or one condition folder of the paper run.'], label, folder);
end

function tf = is_run(d)
tf = exist(d, 'dir') == 7 && (exist(fullfile(d, 'config'), 'file') == 2 || ...
     exist(fullfile(d, 'config.txt'), 'file') == 2 || exist(fullfile(d, 'spike_p_partial.dat'), 'file') == 2 || ...
     exist(fullfile(d, 'dat_files', 'spike_p_partial.dat'), 'file') == 2);
end

function tf = has_run_below(folder, depth)
tf = false;
if depth < 1, return; end
d = dir(folder);
for k = 1:numel(d)
    if ~d(k).isdir || any(strcmp(d(k).name, {'.', '..'})), continue; end
    p = fullfile(folder, d(k).name);
    if is_run(p) || has_run_below(p, depth - 1), tf = true; return; end
end
end

function check_original(folder)
if exist(folder, 'dir') ~= 7 || isempty(dir(fullfile(folder, 'spk_*.dat')))
    error(['Large scale: no spk_*.dat files in\n  %s\nSelect the folder with the full-scale spike files ' ...
           '(spk_CA3_Pyramidal.dat, spk_CA3_Basket.dat, spk_CA3_MFA_ORDEN.dat, ...).'], folder);
end
end
