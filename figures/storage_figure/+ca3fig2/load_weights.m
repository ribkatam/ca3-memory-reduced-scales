function W = load_weights(S,nPC,assemblies)
%LOAD_WEIGHTS PC->PC weight snapshots (rows = POST, columns = PRE, NaN = no synapse).
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
if nargin < 3, assemblies = {}; end
roots = unique_paths({S.weightDir, S.trialDir, fullfile(S.trialDir,'dat_files')});

evo = S.evolutionCheckpoints;
if ischar(evo) && strcmpi(evo,'auto')
    evo = discover_presentations(roots);
end
allP = unique([S.checkpoints(:); evo(:)])';

cache = containers.Map('KeyType','double','ValueType','any');
src   = containers.Map('KeyType','double','ValueType','any');
for p = allP
    path = find_snapshot(S,roots,p);
    if isempty(path), continue; end
    cache(p) = read_matrix(path,nPC);
    src(p) = path;
end

W = struct();
W.presentations = S.checkpoints;
W.matrices = cell(size(S.checkpoints));
W.sources  = cell(size(S.checkpoints));
W.missing  = [];
for j = 1:numel(S.checkpoints)
    p = S.checkpoints(j);
    if isKey(cache,p)
        W.matrices{j} = cache(p); W.sources{j} = src(p);
    else
        W.missing(end+1) = p; %#ok<AGROW>
    end
end

asmOrder = [];
asmBounds = zeros(0,2);
for a = 1:numel(assemblies)
    ids = setdiff(assemblies{a}(:), asmOrder, 'stable');
    if isempty(ids), continue; end
    asmBounds(end+1,:) = numel(asmOrder) + [1 numel(ids)]; %#ok<AGROW>
    asmOrder = [asmOrder; ids]; %#ok<AGROW>
end
count = min(S.weightNeuronsShown, nPC);
bg = setdiff((0:nPC-1)', asmOrder);
nBg = max(0, count - numel(asmOrder));
if nBg > 0 && ~isempty(bg)
    bg = bg(unique(round(linspace(1,numel(bg),min(nBg,numel(bg))))));
else
    bg = zeros(0,1);
end
order = [asmOrder; bg];
order = order(1:min(count,numel(order)));
asmBounds = asmBounds(asmBounds(:,1) <= numel(order),:);
asmBounds(:,2) = min(asmBounds(:,2), numel(order));
W.order = order;                 % zero-based PC ids in display order
W.assemblyBounds = asmBounds;    % rows [first last] in display order
W.nBackgroundShown = numel(bg);

label = zeros(nPC,1);            % 0 = background, k = assembly k
for a = 1:numel(assemblies)
    label(assemblies{a}(:)+1) = a;
end
[POST,PRE] = ndgrid(label,label);
within  = POST>0 & PRE>0 & POST==PRE;
between = ~within;
ks = sort(cell2mat(keys(cache)));
W.evolution = struct('presentations',ks, ...
    'withinMean',nan(size(ks)),'withinSD',nan(size(ks)), ...
    'otherMean',nan(size(ks)),'otherSD',nan(size(ks)), ...
    'nWithin',nan(size(ks)),'nOther',nan(size(ks)));
for j = 1:numel(ks)
    M = cache(ks(j));
    v = M(within & isfinite(M)); o = M(between & isfinite(M));
    W.evolution.withinMean(j) = mean(v); W.evolution.withinSD(j) = std(v);
    W.evolution.otherMean(j)  = mean(o); W.evolution.otherSD(j)  = std(o);
    W.evolution.nWithin(j) = numel(v);   W.evolution.nOther(j) = numel(o);
end
W.hasAssemblies = ~isempty(assemblies);
end

function p = discover_presentations(roots)
p = [];
for r = 1:numel(roots)
    if ~isfolder(roots{r}), continue; end
    d = [dir(fullfile(roots{r},'network_pres_*.dat')); dir(fullfile(roots{r},'network*p.dat')); ...
         dir(fullfile(roots{r},'weights_PC_PC_p*.csv'))];
    for k = 1:numel(d)
        tok = regexp(d(k).name,'^(?:network_pres_(\d+)\.dat|network(\d+)p\.dat|weights_PC_PC_p(\d+)\.csv)$','tokens','once');
        if ~isempty(tok)
            tok = tok(~cellfun(@isempty,tok));
            if ~isempty(tok), p(end+1) = str2double(tok{1}); end %#ok<AGROW>
        end
    end
end
p = unique(p);
end

function path = find_snapshot(S,roots,p)
key = sprintf('p%03d',p);
cand = {};
if isfield(S.snapshotFiles,key), cand = {char(S.snapshotFiles.(key))}; end
cand = [cand {sprintf('network_pres_%d.dat',p), sprintf('network%dp.dat',p), ...
    sprintf('weights_PC_PC_p%03d.csv',p), sprintf('weights_PC_PC_p%03d.txt',p)}];
path = '';
for x = 1:numel(cand)
    if isfile(cand{x}), path = cand{x}; return; end
    for q = 1:numel(roots)
        f = fullfile(roots{q},cand{x});
        if isfile(f), path = f; return; end
    end
end
end

function M = read_matrix(path,nPC)
[~,~,ext] = fileparts(path);
if strcmpi(ext,'.dat')
    if exist('SimulationReader','class')~=8 && exist('SimulationReader','file')~=2
        error('CA3:Reader','Add SimulationReader to the MATLAB path to read %s.',path);
    end
    SR = SimulationReader(path,true);
    if prod(SR.groups(1).grid3D)~=nPC
        error('CA3:Weights','Snapshot %s has %d PCs, expected %d.',path,prod(SR.groups(1).grid3D),nPC);
    end
    id   = (SR.syns.gGrpIdPre==0) & (SR.syns.gGrpIdPost==0);
    pre  = double(SR.syns.grpNIdPre(id)) + 1;
    post = double(SR.syns.grpNIdPost(id)) + 1;
    vals = double(SR.syns.weights(id));
    if any(pre<1 | post<1 | pre>nPC | post>nPC), error('CA3:Weights','Invalid PC synapse ID in %s.',path); end
    idx = sub2ind([nPC nPC],post,pre);
    if numel(unique(idx))~=numel(idx), error('CA3:Weights','Duplicate PC synapse in %s.',path); end
    M = nan(nPC,nPC);
    M(idx) = vals;                   % WS() convention: row POST, column PRE
else
    M = readmatrix(path,'FileType','text');
    if ~isequal(size(M),[nPC nPC])
        error('CA3:Weights','Weight matrix %s is not %d-by-%d.',path,nPC,nPC);
    end
end
if any(isinf(M(:))), error('CA3:Weights','Infinite weight in %s.',path); end
end

function out = unique_paths(c)
out = {};
for k = 1:numel(c)
    if isempty(c{k}), continue; end
    if ~any(strcmp(out,c{k})), out{end+1} = c{k}; end %#ok<AGROW>
end
end
