function R = analyze(example,runs,S)
%ANALYZE Per-trial retrieval measures from recorded spikes.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
T  = S.recruitWindowMs(1):S.recruitStepMs:S.recruitWindowMs(2);
gN = {'cued','uncued','nontarget','basket','mfa'};
win = S.retrievalWindowMs;
cw  = S.chanceWindowMs;
if isempty(cw), cw = [-(win(2)-win(1)) 0]; end

rows = struct('run',{},'trial',{},'pattern',{},'repetition',{},'cueFraction',{}, ...
    'curves',{},'uncuedRecall',{},'uncuedChance',{},'otherAsmActive',{}, ...
    'backgroundActive',{},'nonTargetActive',{},'nonTargetChance',{},'pcc',{},'pccCue',{},'pccExcl',{}, ...
    'recon',{},'cueLatency',{},'success',{},'trained',{},'untrained',{},'training',{}, ...
    'presentations',{},'asm',{},'spec',{});   % same order as the fields are filled in below
for r = 1:numel(runs)
    e = runs(r);
    nPC = e.n(1);
    allPC = (0:nPC-1)';
    allAsm = unique(cell2mat(cellfun(@(a) a(:), e.assemblies(:), 'UniformOutput', false)));
    for k = 1:numel(e.trials)
        tr = e.trials(k);
        G = groups(e, tr);
        t = e.spikes(:,2) - tr.onsetMs;
        id = e.spikes(:,1);
        x = struct();
        x.run = r; x.trial = k; x.pattern = tr.pattern; x.repetition = tr.repetition;
        x.cueFraction = tr.cueFraction;

        C = nan(numel(gN),numel(T));
        for g = 1:numel(gN)
            m = G.(gN{g});
            if isempty(m), continue; end
            sel = ismember(id,m);
            C(g,:) = fraction_active(t(sel),id(sel),T,S.activityWindowMs,numel(m));
        end
        x.curves = C;

        act    = unique(id(t>=win(1) & t<win(2)));
        actPre = unique(id(t>=cw(1) & t<cw(2)));
        unc   = G.uncued;
        other = setdiff(allAsm, tr.assembly);
        bgr   = setdiff(allPC, allAsm);
        x.uncuedRecall     = frac_in(unc,act);
        x.uncuedChance     = frac_in(unc,actPre);
        x.otherAsmActive   = frac_in(other,act);
        x.backgroundActive = frac_in(bgr,act);
        x.nonTargetActive  = frac_in(G.nontarget,act);
        x.nonTargetChance  = frac_in(G.nontarget,actPre);

        counts = accumarray(id(t>=win(1) & t<win(2) & id<nPC)+1, 1, [nPC 1]);
        resp   = double(counts > 0);          % binary response (Methods): active = at least one spike
        stored = double(ismember(allPC,tr.assembly));
        cueV   = double(ismember(allPC,tr.cue));
        x.pcc    = pearson(resp,stored);
        x.pccCue = pearson(cueV,stored);
        keep = ~ismember(allPC,tr.cue);
        x.pccExcl = pearson(resp(keep),stored(keep));
        x.recon = 100*(x.pcc - x.pccCue)/(1 - x.pccCue);   % NaN when no PC fires in the window

        lat = nan(numel(tr.cue),1);
        for q = 1:numel(tr.cue)
            tq = t(id==tr.cue(q) & t>=0 & t<e.intervalMs/2);
            if ~isempty(tq), lat(q) = min(tq); end
        end
        lat = lat(isfinite(lat));
        if isempty(lat), x.cueLatency = NaN; else, x.cueLatency = median(lat); end

        if isempty(unc)
            x.success = NaN;      % full cue: completion undefined
        else
            off = x.nonTargetActive;
            if isfield(S,'offTargetRelativeToBaseline') && S.offTargetRelativeToBaseline
                off = x.nonTargetActive - x.nonTargetChance;
            end
            x.success = double(x.uncuedRecall >= S.minUncuedActiveFraction && ...
                (~S.successNeedsNonTargetControl || off <= S.maxNonTargetActiveFraction));
        end
        x.trained = strcmpi(e.condition,'trained');
        x.untrained = strcmpi(e.condition,'untrained');
        x.training = strcmpi(e.condition,'training');
        x.presentations = NaN;
        if isfield(e,'presentationsTrain'), x.presentations = e.presentationsTrain; end
        x.asm = find(cellfun(@(a) isequal(sort(a(:)),sort(tr.assembly(:))), example.assemblies),1);
        if isempty(x.asm), x.asm = NaN; end
        nA = numel(example.assemblies);
        x.spec = nan(1,nA+1);
        for q = 1:nA
            qa = find(cellfun(@(a) isequal(sort(a(:)),sort(example.assemblies{q}(:))), e.assemblies),1);
            if isempty(qa), continue; end
            x.spec(q) = frac_in(setdiff(e.assemblies{qa}(:),tr.cue(:)),act);
        end
        x.spec(end) = frac_in(bgr,act);
        rows(end+1) = x; %#ok<AGROW>
    end
end

R = struct();
R.timeMs = T; R.names = gN; R.trials = rows;
R.retrievalWindowMs = win; R.chanceWindowMs = cw;

ex = find([rows.run]==1);   % the example run is always the trained run
if isnumeric(S.exampleTrial) && numel(S.exampleTrial)==2
    pick = ex([rows(ex).pattern]==S.exampleTrial(1) & [rows(ex).repetition]==S.exampleTrial(2));
    if isempty(pick), error('CA3:Example','Example trial [%d %d] not found.',S.exampleTrial); end
    pick = pick(1); R.exampleRule = sprintf('pattern %d, repetition %d (fixed)',S.exampleTrial);
else
    score = [rows(ex).uncuedRecall] + 1e-3*[rows(ex).pccExcl];   % recall, ties broken by PCC
    score(~isfinite(score)) = -Inf;
    [~,o] = sort(score);
    pick = ex(o(ceil(numel(o)/2)));
    R.exampleRule = 'median trial by uncued recall';
end
R.example = rows(pick);
R.exampleTrial = runs(1).trials(R.example.trial);

e = runs(1); tr = R.exampleTrial; nPC = e.n(1);
t = e.spikes(:,2) - tr.onsetMs;
act = unique(e.spikes(t>=win(1) & t<win(2) & e.spikes(:,1)<nPC,1));
R.storedIDs = tr.assembly; R.cueIDs = tr.cue;
R.outputIDs = act;
R.recoveredIDs = intersect(setdiff(tr.assembly,tr.cue), act);
R.falsePositiveIDs = setdiff(act, tr.assembly);

f0 = R.example.cueFraction;
same = abs([rows.cueFraction]-f0) < 1e-9 & [rows.trained];   % example run and other seeds
R.nTimeTrials = sum(same);
for g = 1:numel(gN)
    D = cell2mat(arrayfun(@(z) z.curves(g,:), rows(same)', 'UniformOutput', false));
    [m,lo,hi] = mean_ci(D,S.ciLevel);
    R.timeMean.(gN{g}) = m; R.timeLo.(gN{g}) = lo; R.timeHi.(gN{g}) = hi;
    R.timeTrials.(gN{g}) = D;
end
lat = [rows([rows.run]==1).cueLatency];
lat = lat(isfinite(lat));
if isempty(lat), R.cueLatencyMs = NaN; else, R.cueLatencyMs = median(lat); end

R.pcc     = [rows(same).pcc];
R.pccCue  = [rows(same).pccCue];
R.pccExcl = [rows(same).pccExcl];
R.recall  = [rows(same).uncuedRecall];
R.chance  = [rows(same).uncuedChance];
R.recon   = [rows(same).recon];              % reconstruction (%), one value per trial
R.offTarget = [rows(same).nonTargetActive];  % fraction of PCs outside the cued assembly that fire
R.nSeedRuns = numel(unique([rows(same).run]));

names = {'Trained network','Untrained network'};
flags = [true false];
R.cond = struct('name',{},'fracs',{},'success',{},'ciLow',{},'ciHigh',{},'nTrials',{},'nRuns',{});
for c = 1:2
    if flags(c), rc = rows([rows.trained]); else, rc = rows([rows.untrained]); end
    if isempty(rc), continue; end
    fr = unique(round([rc.cueFraction]*1e9)/1e9);
    q = struct('name',names{c},'fracs',fr,'success',nan(size(fr)),'ciLow',nan(size(fr)), ...
        'ciHigh',nan(size(fr)),'nTrials',zeros(size(fr)),'nRuns',zeros(size(fr)));
    for j = 1:numel(fr)
        sel = abs([rc.cueFraction]-fr(j)) < 1e-9;
        z = [rc(sel).success]; z = z(isfinite(z));
        q.nTrials(j) = numel(z);
        q.nRuns(j) = numel(unique([rc(sel).run]));
        if isempty(z), continue; end
        q.success(j) = mean(z);
        [q.ciLow(j),q.ciHigh(j)] = wilson(sum(z),numel(z),S.ciLevel);
    end
    R.cond(end+1) = q;
end
R.fracs = R.cond(1).fracs; R.success = R.cond(1).success; R.ciLow = R.cond(1).ciLow;
R.ciHigh = R.cond(1).ciHigh; R.nTrials = R.cond(1).nTrials; R.nRuns = R.cond(1).nRuns;

sameU = abs([rows.cueFraction]-f0) < 0.05 & [rows.untrained];
R.pccPre = [rows(sameU).pcc]; R.pccExclPre = [rows(sameU).pccExcl];
post = find([rows.run]==1 & abs([rows.cueFraction]-f0) < 1e-9);
P = struct('pattern',[rows(post).pattern],'repetition',[rows(post).repetition], ...
    'asm',[rows(post).asm],'post',[rows(post).pcc],'postExcl',[rows(post).pccExcl], ...
    'pre',nan(1,numel(post)),'preExcl',nan(1,numel(post)),'cue',[rows(post).pccCue], ...
    'preRow',nan(1,numel(post)));
iu = find(sameU); used = false(size(iu));
for pass = 1:2
    for k = 1:numel(post)
        if isfinite(P.preRow(k)), continue; end
        ok = ~used & [rows(iu).asm]==P.asm(k);
        if pass==1, ok = ok & [rows(iu).repetition]==P.repetition(k); end
        m = find(ok,1);
        if ~isempty(m)
            used(m) = true; P.preRow(k) = iu(m);
            P.pre(k) = rows(iu(m)).pcc; P.preExcl(k) = rows(iu(m)).pccExcl;
        end
    end
end
P.hasPre = any(isfinite(P.pre));
P.nUntrained = numel(iu); P.nUnpairedUntrained = sum(~used);
R.paired = P;
R.preExample = [];
pre = [];
R.ioExample = R.example; ioTrial = R.exampleTrial; R.ioRule = R.exampleRule;
ke = find(post==pick,1);
if isempty(ke) || ~isfinite(P.preRow(ke))
    kp = find(isfinite(P.preRow),1);
    if ~isempty(kp)
        ke = kp;
        R.ioExample = rows(post(kp));
        ioTrial = runs(1).trials(R.ioExample.trial);
        R.ioRule = 'first trial with a before-training partner';
        warning('CA3:PrePair',['The example trial (pattern %d, repetition %d) has no before-training ' ...
            'partner; panel B uses pattern %d, repetition %d instead.'],R.example.pattern, ...
            R.example.repetition,R.ioExample.pattern,R.ioExample.repetition);
    elseif any(sameU)
        warning('CA3:PrePair',['No before-training trial presented the same assembly as any trained ' ...
            'trial; panel B shows "Not recorded".']);
    end
end
if ~isempty(ke) && isfinite(P.preRow(ke))
    u = rows(P.preRow(ke));
    R.preExample = u;
    pre = struct('run',runs(u.run),'trial',runs(u.run).trials(u.trial));
end
R.ioTrial = ioTrial;
R.io = io_maps(runs(1),ioTrial,S,pre);

nPat = numel(example.assemblies);
R.spec = nan(nPat,nPat+1); R.specN = zeros(nPat,1);
is = find(same);
for p = 1:nPat
    sel = is([rows(is).asm]==p);
    R.specN(p) = numel(sel);
    if isempty(sel), continue; end
    vals = cell2mat(arrayfun(@(z) z.spec(:)', rows(sel)', 'UniformOutput', false));
    for q = 1:nPat+1
        v = vals(:,q); v = v(isfinite(v));
        if ~isempty(v), R.spec(p,q) = mean(v); end
    end
end

tr = abs([rows.cueFraction]-f0) < 1e-9 & ([rows.trained] | [rows.training]) & isfinite([rows.presentations]);
ps = unique([rows(tr).presentations]);
R.training = struct('presentations',ps,'recon',{cell(1,numel(ps))},'recall',{cell(1,numel(ps))}, ...
    'offTarget',{cell(1,numel(ps))},'nRuns',zeros(1,numel(ps)));
for j = 1:numel(ps)
    sel = find(tr & [rows.presentations]==ps(j));
    R.training.recon{j} = [rows(sel).recon];
    R.training.recall{j} = 100*[rows(sel).uncuedRecall];
    R.training.offTarget{j} = 100*[rows(sel).nonTargetActive];
    R.training.nRuns(j) = numel(unique([rows(sel).run]));
end
end

function M = io_maps(e,tr,S,pre)
nPC = e.n(1);
rowOrder = @(trx) [sort(trx.cue(:)); sort(setdiff(trx.assembly(:),trx.cue(:))); ...
    setdiff((0:nPC-1)',trx.assembly(:))];
order = rowOrder(tr);
edges = S.ioWindowMs(1):S.ioBinMs:S.ioWindowMs(2);
M.order = order; M.edges = edges; M.nTarget = numel(tr.assembly); M.nCue = numel(tr.cue);
M.cueIDs = tr.cue(:);
M.partial = rate_map(e.spikes,tr.onsetMs,order,edges);
M.hasFull = ~isempty(e.spikesFull);
if M.hasFull
    M.full = rate_map(e.spikesFull,tr.onsetMs,order,edges);
else
    M.full = repmat(double(ismember(order,tr.assembly)),1,numel(edges)-1);   % pattern file
end
M.hasPre = ~isempty(pre);
if M.hasPre
    M.pre = rate_map(pre.run.spikes,pre.trial.onsetMs,rowOrder(pre.trial),edges);
    M.preFolder = pre.run.folder;
else
    M.pre = []; M.preFolder = '';
end
pct = 100; if isfield(S,'ioNormPercentile') && ~isempty(S.ioNormPercentile), pct = S.ioNormPercentile; end
v = M.partial(:);
if M.hasFull, v = [v; M.full(:)]; end
if M.hasPre, v = [v; M.pre(:)]; end
v = sort(v(v>0));
if isempty(v), mx = 1; else, mx = v(max(1,ceil(pct/100*numel(v)))); end
M.partial = min(M.partial/mx,1);
if M.hasFull, M.full = min(M.full/mx,1); end
if M.hasPre, M.pre = min(M.pre/mx,1); end
M.maxRateHz = mx;
end

function X = rate_map(spk,onset,order,edges)
t = spk(:,2) - onset;
X = zeros(numel(order),numel(edges)-1);
[tf,row] = ismember(spk(:,1),order);
keep = tf & t>=edges(1) & t<edges(end);
if ~any(keep), return; end
col = discretize_local(t(keep),edges);
X = accumarray([row(keep) col],1,size(X)) / ((edges(2)-edges(1))/1000);   % Hz
end

function c = discretize_local(t,edges)
c = zeros(size(t));
for k = 1:numel(t)
    c(k) = find(t(k) >= edges, 1, 'last');
end
c = min(c,numel(edges)-1);
end

function G = groups(e,tr)
allPC = (0:e.n(1)-1)';
G = struct('cued',tr.cue(:), 'uncued',setdiff(tr.assembly(:),tr.cue(:)), ...
    'nontarget',setdiff(allPC,tr.assembly(:)), ...
    'basket',(e.n(1):e.n(1)+e.n(2)-1)', ...
    'mfa',(e.n(1)+e.n(2):sum(e.n)-1)');
end

function f = fraction_active(t,id,T,w,nMembers)
f = zeros(1,numel(T));
if isempty(t), return; end
for j = 1:numel(T)
    f(j) = numel(unique(id(t>T(j)-w & t<=T(j)))) / nMembers;
end
end

function v = frac_in(members,active)
if isempty(members), v = NaN; else, v = mean(ismember(members,active)); end
end

function r = pearson(a,b)
a = a(:) - mean(a); b = b(:) - mean(b);
d = sqrt(sum(a.^2)*sum(b.^2));
if d == 0, r = NaN; else, r = sum(a.*b)/d; end
end

function [m,lo,hi] = mean_ci(D,level)
n = size(D,1);
m = mean(D,1);
if n < 2, lo = nan(size(m)); hi = lo; return; end
df = n - 1;
x = betaincinv(1-level, df/2, 0.5);    % P(|t| > tc) = 1-level
tc = sqrt(df*(1-x)/x);
h = tc*std(D,0,1)/sqrt(n);
lo = max(0,m-h); hi = min(1,m+h);
end

function [lo,hi] = wilson(k,n,level)
z = sqrt(2)*erfinv(level);
p = k/n; den = 1 + z^2/n;
c = (p + z^2/(2*n))/den;
h = z*sqrt(p*(1-p)/n + z^2/(4*n^2))/den;
lo = max(0,c-h); hi = min(1,c+h);
end
