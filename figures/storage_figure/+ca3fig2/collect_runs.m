function runs = collect_runs(example,S)
%COLLECT_RUNS Example run plus any compatible runs found under the sweep folders.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
runs = example;
roots = {}; conds = {};
if isfield(S,'sweepRoot') && ~isempty(S.sweepRoot), roots{end+1} = S.sweepRoot; conds{end+1} = 'trained'; end
if isfield(S,'untrainedSweepRoot') && ~isempty(S.untrainedSweepRoot)
    roots{end+1} = S.untrainedSweepRoot; conds{end+1} = 'untrained';
end
if isfield(S,'trainingRoots') && ~isempty(S.trainingRoots)
    tr = S.trainingRoots; if ischar(tr), tr = {tr}; end
    for k = 1:numel(tr), roots{end+1} = tr{k}; conds{end+1} = 'training'; end %#ok<AGROW>
end
for rr = 1:numel(roots)
    runs = add_runs(runs,example,S,roots{rr},conds{rr});
end
end

function runs = add_runs(runs,example,S,root,cond)
if ~isfolder(root), error('CA3:Sweep','Sweep folder does not exist: %s',root); end
folders = unique(find_run_folders(root,6));
for j = 1:numel(folders)
    name = folders{j};
    if any(strcmp({runs.folder},name)), continue; end      % the example run, or a run already added
    hasCue = isfile(fullfile(name,'partial_cues_test.txt')) || isfile(fullfile(name,'partial_cues_test'));
    hasAsm = isfile(fullfile(name,'target_assemblies_train.txt')) || isfile(fullfile(name,'target_assemblies_train'));
    if ~(hasCue && hasAsm)
        warning('CA3:SkipSweepRun','Skipping %s: missing recorded pattern or cue files.',name);
        continue;
    end
    try
        other = ca3fig2.load_run(name,S);
    catch ME
        warning('CA3:SkipSweepRun','Skipping %s: %s',name,ME.message);
        continue;
    end
    if ~isequal(other.n,example.n)
        warning('CA3:SkipSweepRun','Skipping %s: different population sizes.',name);
        continue;
    end
    other.condition = cond;
    runs(end+1) = other; %#ok<AGROW>
end
end

function out = find_run_folders(root,depth)
out = {};
if isfile(fullfile(root,'config.txt')) || isfile(fullfile(root,'config')), out{end+1} = root; end
if depth < 1, return; end
d = dir(root);
for k = 1:numel(d)
    if ~d(k).isdir || any(strcmp(d(k).name,{'.','..'})), continue; end
    out = [out find_run_folders(fullfile(root,d(k).name),depth-1)]; %#ok<AGROW>
end
end
