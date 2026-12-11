function S = storage_settings_for(picked, S)
%STORAGE_SETTINGS_FOR Settings of the storage figure for a picked folder (no dialog).
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
if nargin < 2 || isempty(S), S = figure2_settings(); end
picked = regexprep(picked,'[\\/]+$','');
isRun = @(d) exist(d,'dir')==7 && (exist(fullfile(d,'config'),'file')==2 || exist(fullfile(d,'config.txt'),'file')==2 || ...
    exist(fullfile(d,'spike_p_partial.dat'),'file')==2 || exist(fullfile(d,'dat_files','spike_p_partial.dat'),'file')==2);
if isRun(picked)
    S.trialDir = picked;
elseif isRun(fullfile(picked,'trained'))
    S.trialDir = fullfile(picked,'trained');
    cand = fullfile(picked,'untrained');
    if isempty(S.untrainedDir) && isRun(cand), S.untrainedDir = cand; end
else
    seedDirs = {}; num = [];
    asm = dir(fullfile(picked,'assembly_*'));
    for a = 1:numel(asm)
        if ~asm(a).isdir, continue; end
        sd = dir(fullfile(picked,asm(a).name,'seed_*'));
        for k = 1:numel(sd)
            d = fullfile(picked,asm(a).name,sd(k).name);
            if sd(k).isdir && isRun(d)
                seedDirs{end+1} = d; %#ok<AGROW>
                num(end+1) = str2double(regexprep(sd(k).name,'^seed_','')); %#ok<AGROW>
            end
        end
    end
    if isempty(seedDirs)
        error(['No run found in:\n  %s\nSelect a condition folder of the paper run (it holds assembly_N/seed_S ' ...
               'folders), a run folder with config.txt, or a parent folder with a "trained" subfolder.'],picked);
    end
    [~,o] = sort(num); seedDirs = seedDirs(o);
    pickK = 1;
    for k = 1:numel(seedDirs)
        d = seedDirs{k};
        if ~isempty(dir(fullfile(d,'dat_files','network*p.dat'))) || ~isempty(dir(fullfile(d,'network*p.dat'))) || ...
           ~isempty(dir(fullfile(d,'weights_PC_PC_p*.csv')))
            pickK = k; break;
        end
    end
    S.trialDir  = seedDirs{pickK};
    S.sweepRoot = picked;
    [parent,name] = fileparts(picked);
    tok = regexp(name,'^(p\d+_a\d+_c\d+)_t\d+$','tokens','once');
    S.trainingRoots = {};
    if ~isempty(tok)
        sib = dir(fullfile(parent,[tok{1} '_t*']));
        sib = sib([sib.isdir]);
        for k = 1:numel(sib)
            if ~strcmp(sib(k).name,name), S.trainingRoots{end+1} = fullfile(parent,sib(k).name); end %#ok<AGROW>
        end
    end
end
S.weightDir = S.trialDir;
if ~isempty(S.sweepRoot), S.outDir = fullfile(S.sweepRoot,'figure2_outputs');
else, S.outDir = fullfile(S.trialDir,'figure2_outputs'); end
end
