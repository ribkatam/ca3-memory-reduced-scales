function T = load_run(folder,S)
%LOAD_RUN Load one CARLsim PATTERN run.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
folder = char(folder);
if ~isfolder(folder), error('CA3:MissingFolder','Missing run folder: %s',folder); end

[cfg,cf] = read_config(folder);
n = population_sizes(folder,cfg,S);
names = S.populationNames;
for j = 0:2
    f = sprintf('group_name_%d',j);
    if isfield(cfg,f), names{j+1} = cfg.(f); end
end

nPat   = cfg_num(cfg,'num_patterns',S.numPatterns);
settle = cfg_num(cfg,'pattern_settle_duration',S.patternSettleMs);
nSpk   = cfg_num(cfg,'num_spikes',S.numSpikes);
stim   = cfg_num(cfg,'stim_duration',S.stimDurationMs);
step   = cfg_num(cfg,'step_duration',S.stepDurationMs);
isi    = cfg_num(cfg,'inter_stim_interval',S.interStimulusMs);
nRep   = cfg_num(cfg,'max_presentation_test',max(1,S.repetition));
startup = cfg_num(cfg,'memory_startup_duration_ms',0);
if ~isfinite(startup), startup = 0; end
nTrain = cfg_num(cfg,'max_presentation_train',NaN);   % training presentations of this run
stim   = nSpk*floor(floor(stim/nSpk)/step)*step;   % simulator rounding
if any(~isfinite([nPat settle nSpk stim step isi nRep])) || stim<=0 || isi<=0
    error('CA3:Timing','Invalid pattern timing in configuration.');
end
period = stim + isi;
onsetShift = 0;
if isfield(S,'cueOnsetOffsetMs') && ~isempty(S.cueOnsetOffsetMs), onsetShift = S.cueOnsetOffsetMs; end
W = [S.fullRasterWindowMs; S.recruitWindowMs; S.retrievalWindowMs; S.zoomWindowMs];
if any(W(:,2) > period)
    error('CA3:Window','An analysis window ends after the next stimulus starts (period %g ms).',period);
end
if any(W(:,1) < -isi)
    error('CA3:Window','An analysis window starts before the previous inter-stimulus interval.');
end

asmFile = find_existing({fullfile(folder,'target_assemblies_train.txt'), fullfile(folder,'target_assemblies_train')});
cueFile = find_existing({fullfile(folder,'partial_cues_test.txt'), fullfile(folder,'partial_cues_test')});
if ~isempty(asmFile) && ~isempty(cueFile)
    assemblies = read_pattern_lines(asmFile);
    cues       = read_pattern_lines(cueFile);
    if numel(assemblies)~=nPat || numel(cues)~=nPat
        error('CA3:Patterns','Pattern files must have exactly %d lines (one per pattern).',nPat);
    end
    membership = 'Recorded simulator pattern files';
elseif S.assumeContiguousAssemblies
    assemblies = cell(1,nPat); cues = cell(1,nPat);
    for p = 1:nPat
        shift = (p-1)*S.assemblySize;
        assemblies{p} = shift + (0:S.assemblySize-1);
        cues{p} = shift + (0:round(S.assemblySize*S.cueFraction)-1);
    end
    membership = 'ASSUMED contiguous assemblies and first-fraction cues; verify!';
else
    error('CA3:Patterns',['Missing target_assemblies_train or partial_cues_test in %s. ' ...
        'Copy them into the folder or set S.assumeContiguousAssemblies=true.'],folder);
end
for p = 1:nPat
    a = double(assemblies{p}(:)); c = double(cues{p}(:));
    if isempty(a) || numel(unique(a))~=numel(a) || any(a<0 | a>=n(1)) || ...
            ~all(ismember(c,a)) || numel(unique(c))~=numel(c)
        error('CA3:Patterns','Invalid assembly or cue membership for pattern %d.',p);
    end
    assemblies{p} = a; cues{p} = c;
end

[spk,spikeSources] = read_spikes(folder,names,n,S,'partial');
try
    [spkFull,fullSources] = read_spikes(folder,names,n,S,'full');
catch ME
    spkFull = zeros(0,2); fullSources = {ME.message};
end

tr = struct('pattern',{},'repetition',{},'onsetMs',{},'assembly',{},'cue',{},'cueFraction',{});
for r = 1:nRep
    for p = 1:nPat
        k = numel(tr) + 1;
        tr(k).pattern = p;
        tr(k).repetition = r;
        tr(k).onsetMs = settle + startup + ((r-1)*nPat + p-1)*period + onsetShift;
        tr(k).assembly = assemblies{p};
        tr(k).cue = cues{p};
        tr(k).cueFraction = numel(cues{p})/numel(assemblies{p});
    end
end
recorded = true(1,numel(tr));
for k = 1:numel(tr)
    t = spk(:,2) - tr(k).onsetMs;
    recorded(k) = any(t >= S.fullRasterWindowMs(1) & t <= S.fullRasterWindowMs(2));
end
if S.dropSilentTrials && ~all(recorded)
    warning('CA3:SilentTrials',['%d of %d presentations have no spikes in any population ' ...
        '(probably outside the recording) and were dropped.'],sum(~recorded),numel(tr));
    tr = tr(recorded);
end
if isempty(tr), error('CA3:NoTrials','No recorded test presentations in %s.',folder); end

sel = find([tr.pattern]==S.patternIndex & [tr.repetition]==S.repetition, 1);
if isempty(sel), sel = 1; end

T = struct('folder',folder,'n',n,'names',{names}, ...
    'assemblies',{assemblies},'cues',{cues},'trials',tr, ...
    'nPatterns',nPat,'nRepetitions',nRep, ...
    'assembly',tr(sel).assembly,'cue',tr(sel).cue,'onsetMs',tr(sel).onsetMs, ...
    'cueDurationMs',stim,'intervalMs',period, ...
    'spikes',spk,'spikesFull',spkFull,'membershipSource',membership,'cfg',cfg, ...
    'spikeSources',{spikeSources},'fullSources',{fullSources},'configSource',cf, ...
    'condition','trained','presentationsTrain',nTrain,'startupMs',startup);
end

function [cfg,cf] = read_config(folder)
cf = find_existing({fullfile(folder,'config.txt'),fullfile(folder,'config')});
cfg = struct();
if isempty(cf), return; end
lines = regexp(fileread(cf),'\r?\n','split');
for k = 1:numel(lines)
    line = strtrim(lines{k});
    if isempty(line) || line(1)=='#', continue; end
    toks = regexp(line,'^(\S+)\s+(.+)$','tokens','once');
    if ~isempty(toks), cfg.(matlab.lang.makeValidName(toks{1})) = strtrim(toks{2}); end
end
end

function v = cfg_num(cfg,field,default)
if isfield(cfg,field), v = str2double(cfg.(field)); else, v = default; end
end

function n = population_sizes(folder,cfg,S)
n = S.populationSizes;
if all(isfield(cfg,{'n_0','n_1','n_2'}))
    nc = [str2double(cfg.n_0),str2double(cfg.n_1),str2double(cfg.n_2)];
    if ~isempty(n) && ~isequal(double(n(:))',nc)
        error('CA3:Sizes',['Population sizes in config are %s but S.populationSizes is %s. ' ...
            'Set S.populationSizes=[] to trust config.'],mat2str(nc),mat2str(n));
    end
    n = nc;
elseif isempty(n)
    snap = find_existing({fullfile(folder,'network_final.dat'),fullfile(folder,'network_pres_0.dat'), ...
        fullfile(folder,'dat_files','network_final.dat'),fullfile(folder,'dat_files','network_pres_0.dat')});
    if isempty(snap)
        error('CA3:Sizes','No n_0/n_1/n_2 in config and no network_final.dat to infer group sizes.');
    end
    require_reader('SimulationReader',snap);
    SR = SimulationReader(snap,true);
    if numel(SR.groups)~=3
        error('CA3:Sizes','Expected three populations (Pyramidal, Basket, MFA-ORDEN) in %s.',snap);
    end
    n = arrayfun(@(g) prod(g.grid3D),SR.groups);
end
n = double(n(:))';
if numel(n)~=3 || any(n<1 | n~=round(n))
    error('CA3:Sizes','Need three positive integer population sizes.');
end
end

function [spk,sources] = read_spikes(folder,names,n,S,phase)
spk = zeros(0,2);
sources = cell(1,3);
shortNames = {'p','b','o'};
textNames  = {'pyra','b','o'};
for g = 1:3
    name = regexprep(names{g},'[^a-zA-Z0-9_-]','_');
    binary = {sprintf('spike_%s_%s.dat',shortNames{g},phase), sprintf('spike_%s_%s.dat',name,phase)};
    txt    = {sprintf('spikes_%s_%s.txt',name,phase), sprintf('spikes_%s_%s.txt',textNames{g},phase), ...
              sprintf('spikes_%s_%s',textNames{g},phase), sprintf('spikes_%s_%s.txt',shortNames{g},phase)};
    if S.preferBinarySpikeReaders, cand = [binary txt]; else, cand = [txt binary]; end
    paths = {};
    roots = {folder, fullfile(folder,'dat_files')};
    for rr = 1:numel(roots)
        for cc = 1:numel(cand), paths{end+1} = fullfile(roots{rr},cand{cc}); end %#ok<AGROW>
    end
    selected = find_existing(paths);
    if isempty(selected)
        error('CA3:Spikes','Missing %s-cue spikes for population %d (%s): expected spike_%s_%s.dat in %s.', ...
            phase,g,name,shortNames{g},phase,folder);
    end
    sources{g} = selected;
    [~,~,ext] = fileparts(selected);
    if strcmpi(ext,'.dat')
        require_reader('SpikeReader',selected);
        obj = SpikeReader(selected);
        x = obj.readSpikes(-1);          % 2-by-N [time; local id]
        if isempty(x)
            a = zeros(0,2);
        else
            if size(x,1)~=2, error('CA3:Spikes','SpikeReader must return 2-by-N [time; id] in %s.',selected); end
            a = [double(x(2,:))' double(x(1,:))'];
        end
    else
        d = dir(selected);
        if d.bytes==0, a = zeros(0,2); else, a = readmatrix(selected,'FileType','text'); end
        if isempty(a), a = zeros(0,2);
        elseif size(a,2)~=2
            error('CA3:Spikes','Expected two columns (local_neuron_ID, time_ms) in %s.',selected);
        end
    end
    if ~isempty(a) && (any(~isfinite(a(:))) || any(a(:,1)<0 | a(:,1)>=n(g)) || ...
            any(a(:,1)~=floor(a(:,1))) || any(a(:,2)<0))
        error('CA3:Spikes','Invalid spike data or local neuron IDs in %s.',selected);
    end
    a(:,1) = a(:,1) + sum(n(1:g-1));
    spk = [spk; a]; %#ok<AGROW>
end
if ~isempty(spk), spk = sortrows(spk,2); end
end

function require_reader(name,file)
if exist(name,'class')~=8 && exist(name,'file')~=2
    error('CA3:Reader','Add %s (CARLsim MATLAB tools) to the MATLAB path to read %s.',name,file);
end
end

function patterns = read_pattern_lines(file)
lines = regexp(fileread(file),'\r?\n','split');
patterns = {};
for k = 1:numel(lines)
    t = strtrim(lines{k});
    if isempty(t), continue; end
    x = sscanf(t,'%d')';
    if numel(x)~=numel(regexp(t,'\s+','split'))
        error('CA3:Patterns','Non-integer pattern member in %s',file);
    end
    patterns{end+1} = x; %#ok<AGROW>
end
end

function selected = find_existing(paths)
selected = '';
for q = 1:numel(paths)
    if isfile(paths{q}), selected = paths{q}; return; end
end
end
