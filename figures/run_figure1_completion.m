function out = run_figure1_completion(baseFolder, tag, limitsTrials, mode, rasterBases)
%RUN_FIGURE1_COMPLETION Figure 2 (storage), Figure 4 (protocol variations) and Supplementary Figures S1, S2.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
here = fileparts(mfilename('fullpath'));
addpath(here); addpath(fullfile(here,'storage_figure'),'-begin');
clear functions; rehash; %#ok<CLFUNC>
used = which('ca3fig2.load_run');
if isempty(used) || ~strncmpi(used,fullfile(here,'storage_figure'),numel(fullfile(here,'storage_figure')))
    error(['MATLAB is using ca3fig2 from:\n  %s\ninstead of\n  %s\n' ...
           'Remove the old Matlab_Figure2 / storage folder from the path (rmpath), then rerun.'],used,fullfile(here,'storage_figure'));
end
if nargin < 1 || isempty(baseFolder)
    baseFolder = uigetdir(pwd,'Select the BASELINE condition folder of the paper run (e.g. p3_a20_c10_t50)');
    if isequal(baseFolder,0), error('Folder selection cancelled. No figure was created.'); end
end
baseFolder = regexprep(baseFolder,'[\\/]+$','');
[trialFolder,baseName] = fileparts(baseFolder);
if isempty(regexp(baseName,'^p\d+_a\d+_c\d+_t\d+$','once'))
    error('Select a condition folder named like p3_a20_c10_t50 (got %s).',baseName);
end
outDir = fullfile(here,'figure1_outputs');
if nargin >= 2 && ~isempty(tag), outDir = fullfile(outDir, tag); end
if exist(outDir,'dir') ~= 7, mkdir(outDir); end
out = fullfile(outDir,'Figure_1_storage_and_completion');
if nargin < 3, limitsTrials = {trialFolder}; end   % default: C-F for this scale only
withLimits = ~isempty(limitsTrials) && any(~cellfun(@isempty, limitsTrials));
if nargin < 4 || isempty(mode), mode = 'all'; end
if nargin < 5, rasterBases = {}; end
scaleKeys = {'0.0001', '0.001', '0.01'};

W = 10.7;              % inches, the drawing width (exported at 17.7 cm by paper_finalize)
hRas = 2.8;            % A: rasters of the three phases (as Figure 1B)
hTop = 3.0;            % B: weights
hLim = 4.2;            % D-G: limits row

S = storage_settings_for(baseFolder);
S.outDir = outDir; S.outBase = [out '_storage'];
S.checkpoints = [0 20 40 50];             % heatmaps in A; every snapshot found feeds the weight curve
S.retrievalWindowMs = [10 20];            % response window: second half of the 20-ms cue (Methods)
S.exampleTrial = 'median';                % or [pattern repetition], e.g. [1 1]
S.weightColormap = 'blue';
tokA = regexp(baseName, '_a(\d+)_', 'tokens', 'once');
if ~isempty(tokA), S.weightNeuronsShown = 4 * str2double(tokA{1}); end
S.panelDMode = 'none';                    % A and B only; the sweeps are C-F
S.showZoom = false;                       % the single-cue close-up is Figure 3A
S.nNonTargetRaster = 20;                  % same number of rows at every scale, so the assembly rows stay readable
S.nMfaRaster = 60;                        % (labels say 'n of N'; evenly spaced cells)
S.panelLetters = 'B';                      % A is the row of phase rasters above
S.weightsOnly = true;                      % no grouped retrieval raster (A(iii) shows retrieval)
S.figureSizeCm = 2.54 * [W hTop];
S.fontSize = 9; S.letterSize = 15; S.titleSize = 11;   % same type sizes as the other paper figures

L = struct();
L.trialFolders = limitsTrials;
if numel(limitsTrials) == 1
    L.base = baseName;                  % one scale: the picked condition is the baseline
    if nargin >= 2 && ~isempty(tag)
        keys = struct('s0001', '0.0001', 's001', '0.001', 's01', '0.01');
        if isfield(keys, tag), L.scaleKeys = {keys.(tag)}; end
    end
end
L.retrievalWindowMs = S.retrievalWindowMs;
L.series = {'training','cue','patterns','size'};
L.letters = 'CDEF';
L.export = false;
L.out = out;            % writes <out>_limits.csv

switch mode
    case 'all'
        Rr = struct('runFolder', S.trialDir, 'letter', 'A');   % the example run of the storage panels
        parts(1).heightIn = hRas; parts(1).draw = @(p) draw_rasters(p,Rr);
        parts(2).heightIn = hTop; parts(2).draw = @(p) draw_storage(p,S);
        if withLimits
            parts(3).heightIn = hLim; parts(3).draw = @(p) draw_limits(p,L);
        end
    case 'storage'
        if isempty(rasterBases), rasterBases = {baseFolder}; end
        letters = 'ABCDE'; n = 0;
        parts = struct('heightIn', {}, 'draw', {});
        for s = 1:numel(rasterBases)
            if isempty(rasterBases{s}), continue; end
            n = n + 1;
            Ss = storage_settings_for(regexprep(rasterBases{s},'[\\/]+$',''));
            Rr = struct('runFolder', Ss.trialDir, 'letter', letters(n), 'scaleKey', scaleKeys{s}, 'showKey', n == 1);
            parts(n).heightIn = hRas; parts(n).draw = @(p) draw_rasters(p,Rr);
        end
        S.panelLetters = letters(n + 1);
        parts(n + 1).heightIn = hTop; parts(n + 1).draw = @(p) draw_storage(p,S);
        out = [out '_storage_all_scales'];
    case 'limits'
        L.series = {'cue','patterns','training','size'};
        L.letters = 'ABCD';
        L.widths = [1.5 1 1 1];
        L.out = [out '_limits_all_scales'];
        parts(1).heightIn = 4.6; parts(1).draw = @(p) draw_limits(p,L);
        out = L.out;
    case 'weights'
        S.panelLetters = ' ';
        parts(1).heightIn = hTop; parts(1).draw = @(p) draw_storage(p,S);
        out = [out '_weights'];
    otherwise
        error('mode must be all, storage, limits or weights.');
end
compose_figure(parts,out,W);
end

function draw_rasters(p,Rr)
Rr.parent = p;
make_figure_rasters(Rr);
end

function draw_storage(p,S)
S.parent = p;
build_figure2(S);
end

function draw_limits(p,L)
L.parent = p;
make_figure_limits(L);
end
