function run_paper_figures(archiveRoots, fullScaleFolder, paperDir)
%RUN_PAPER_FIGURES Draw every paper figure from the archived simulation outputs.
%   run_paper_figures({'s0001','s001','s01'}, 'fullscale', outDir)
%   The first argument lists the folders into which paper_outputs_s0001/s001/s01.tar.gz were
%   extracted; the second is the folder of the large-scale spike files (fullscale_spikes.tar.gz).
%   Writes Figure_1 to Figure_5 and Figure_S1, Figure_S2 (PDF, PNG, SVG) to outDir.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).

here = fileparts(mfilename('fullpath'));
addpath(here);
if nargin < 2, error('Give the extracted archive folders and the full-scale folder.'); end
if ischar(archiveRoots), archiveRoots = {archiveRoots}; end

tags   = {'s0001', 's001', 's01'};
labels = {'0.0001', '0.001', '0.01'};
base   = {'skip', 'skip', 'skip'};
info   = repmat(struct('root', '', 'study', '', 'trial', NaN, 'trialFolder', '', ...
                       'condition', '', 'seeds', 0, 'conditions', 0), 1, 3);

for k = 1:numel(archiveRoots)
    r = resolve_archive(regexprep(archiveRoots{k}, '[\\/]+$', ''));
    slot = find(strcmp(tags, r.tag), 1);
    if isempty(slot), error('%s: unknown scale tag %s (expected s0001, s001 or s01).', r.root, r.tag); end
    if ~strcmp(base{slot}, 'skip'), error('Two archives for scale %s.', labels{slot}); end
    base{slot} = fullfile(r.trialFolder, r.condition);
    info(slot) = rmfield(r, 'tag');
    fprintf('%-7s study %s, trial %d, baseline %s (%d seeds, %d conditions)\n', labels{slot}, ...
            r.study, r.trial, r.condition, r.seeds, r.conditions);
end
if strcmp(base{1}, 'skip'), error('The 0.0001 archive is required.'); end
if exist(fullScaleFolder, 'dir') ~= 7 || isempty(dir(fullfile(fullScaleFolder, 'spk_*.dat')))
    error('Full scale: no spk_*.dat files in %s', fullScaleFolder);
end

write_manifest(fullfile(here, 'paper_figures_manifest.txt'), labels, tags, info, fullScaleFolder);

trials = cell(1, 3);
for s = 1:3, if ~strcmp(base{s}, 'skip'), trials{s} = info(s).trialFolder; end, end
if nargin < 3 || isempty(paperDir), paperDir = fullfile(here, 'paper_figures'); end   % e.g. the LaTeX figures folder
if exist(paperDir, 'dir') ~= 7, mkdir(paperDir); end
seedRun = first_seed_run(base{1});
fprintf('\n=== Figure 1: methods, rasters from %s ===\n', seedRun);
f1 = ca3_methods_figure(struct('runFolder', seedRun), fullfile(paperDir, 'Figure_1.pdf'));
try, ca3_methods_figure_png(f1, fullfile(paperDir, 'Figure_1.png')); catch, end
close(f1);

rb = base; rb(strcmp(rb, 'skip')) = {''};
fprintf('\n=== Figure 2: storage (rasters at every scale, weights at s = 1e-4) ===\n');
o2 = run_figure1_completion(base{1}, tags{1}, {}, 'storage', rb);
copy_out(o2, fullfile(paperDir, 'Figure_2'));
fprintf('\n=== Figure 4: limits of retrieval (all scales) ===\n');
o3 = run_figure1_completion(base{1}, tags{1}, trials, 'limits');
copy_out(o3, fullfile(paperDir, 'Figure_4'));
sNames = {'', 'Figure_S1', 'Figure_S2'};
for s = 2:3
    if strcmp(base{s}, 'skip'), continue; end
    fprintf('\n=== %s: weights at scale %s ===\n', sNames{s}, labels{s});
    oS = run_figure1_completion(base{s}, tags{s}, {}, 'weights');
    copy_out(oS, fullfile(paperDir, sNames{s}));
end

F = [base, {fullScaleFolder}];
fprintf('\n=== Figure 3, network size ===\n');
run_figure2_network_size(F);
copy_out(fullfile(here, 'figure2_outputs', 'Figure_2_network_size'), fullfile(paperDir, 'Figure_3'));
fprintf('\n=== Figure 5, cost of recall ===\n');
run_figure4_cost(F);
copy_out(fullfile(here, 'figure4_outputs', 'Figure_4_cost_of_recall'), fullfile(paperDir, 'Figure_5'));
fprintf('\nPaper figures (18 cm wide): %s\n', paperDir);
fprintf('\nManifest: %s\n', fullfile(here, 'paper_figures_manifest.txt'));
end

function r = resolve_archive(root)
r = struct('root', root, 'tag', '', 'study', '', 'trial', NaN, 'trialFolder', '', ...
           'condition', '', 'seeds', 0, 'conditions', 0);
if exist(root, 'dir') ~= 7, error('Archive folder not found: %s', root); end
po = dir(fullfile(root, 'paper_outputs_s*'));
po = po([po.isdir]);
if numel(po) ~= 1
    error(['%s: expected exactly one paper_outputs_<tag> folder, found %d. Extract one ' ...
           'paper_outputs_<tag>.tar.gz per folder.'], root, numel(po));
end
r.tag = regexprep(po(1).name, '^paper_outputs_', '');
selFile = fullfile(root, po(1).name, 'selected_trial.txt');
if exist(selFile, 'file') ~= 2, error('%s: no selected_trial.txt in %s', root, po(1).name); end
r.trial = str2double(strtrim(fileread(selFile)));
if isnan(r.trial), error('%s: selected_trial.txt does not hold a trial number.', root); end

trialName = sprintf('trial_%05d', r.trial);
studies = dir(fullfile(root, 'results'));
studies = studies([studies.isdir] & ~ismember({studies.name}, {'.', '..'}));
hits = {};
for k = 1:numel(studies)
    t = fullfile(root, 'results', studies(k).name, 'paper', trialName);
    if exist(t, 'dir') == 7, hits{end + 1} = studies(k).name; end %#ok<AGROW>
end
if numel(hits) ~= 1
    error('%s: expected one results/<study>/paper/%s folder (the selected trial), found %d.', ...
          root, trialName, numel(hits));
end
r.study = hits{1};
r.trialFolder = fullfile(root, 'results', r.study, 'paper', trialName);

c = dir(fullfile(r.trialFolder, 'p*_a*_c*_t*'));
c = c([c.isdir]);
if isempty(c), error('%s: no condition folders (p*_a*_c*_t*) in %s', root, r.trialFolder); end
n = zeros(1, numel(c));
for k = 1:numel(c)
    n(k) = numel(dir(fullfile(r.trialFolder, c(k).name, 'assembly_*', 'seed_*')));
end
[best, i] = max(n);
if sum(n == best) > 1
    error('%s: several conditions have %d seeds; cannot tell which is the baseline.', root, best);
end
r.condition = c(i).name;
r.seeds = best;
r.conditions = numel(c);
tok = regexp(r.condition, '^p3_a(\d+)_c(\d+)_t50$', 'tokens', 'once');
if isempty(tok) || str2double(tok{2}) ~= floor(str2double(tok{1}) / 2)
    warning('CA3:Baseline', '%s: baseline %s is not 3 patterns, half cue, 50 presentations.', root, r.condition);
end
if best ~= 10
    warning('CA3:Baseline', '%s: baseline %s has %d seeds (paper: 10, seeds 11-20).', root, r.condition, best);
end
end

function write_manifest(file, labels, tags, info, fullScaleFolder)
fid = fopen(file, 'w');
if fid < 0, warning('Could not write %s', file); return; end
fprintf(fid, 'Paper figures drawn %s from the paper_pipeline.sh archives\n\n', datestr(now, 'yyyy-mm-dd HH:MM'));
for s = 1:3
    if isempty(info(s).root)
        fprintf(fid, '%-7s not drawn (no archive given)\n', labels{s});
        continue;
    end
    fprintf(fid, '%-7s archive %s\n', labels{s}, info(s).root);
    fprintf(fid, '        study %s   trial %d   baseline %s (%d seeds)   %d conditions\n', ...
            info(s).study, info(s).trial, info(s).condition, info(s).seeds, info(s).conditions);
    fprintf(fid, '        Figure 1 -> figure1_outputs/%s/\n', tags{s});
end
fprintf(fid, 'Full scale: %s\n', fullScaleFolder);
fprintf(fid, 'Figures 2 and 4 use the baseline folders above and the full-scale folder.\n');
fclose(fid);
end

function copy_out(src, dst)
ext = {'.pdf', '.png', '.svg'};
for k = 1:numel(ext)
    if exist([src ext{k}], 'file') == 2, copyfile([src ext{k}], [dst ext{k}]); end
end
end

function d = first_seed_run(conditionFolder)
d = '';
a = dir(fullfile(conditionFolder, 'assembly_*'));
best = Inf;
for i = 1:numel(a)
    sd = dir(fullfile(conditionFolder, a(i).name, 'seed_*'));
    for j = 1:numel(sd)
        f = fullfile(conditionFolder, a(i).name, sd(j).name);
        k = str2double(regexprep(sd(j).name, '^seed_', ''));
        if exist(fullfile(f, 'spikes_Pyramidal_full.txt'), 'file') == 2 && k < best, best = k; d = f; end
    end
end
if isempty(d), error('No run with spikes_Pyramidal_full.txt in %s', conditionFolder); end
end

function ca3_methods_figure_png(fig, file)
if exist('exportgraphics', 'file') == 2, exportgraphics(fig, file, 'Resolution', 600, 'BackgroundColor', 'white');
else, print(fig, file, '-dpng', '-r600'); end
end
