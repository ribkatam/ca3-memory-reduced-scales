function X = input_vs_latency(T,W,S)
%INPUT_VS_LATENCY Learned input from the cued pyramidal cells against recruitment time.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
X = struct('ok',false,'presentation',NaN,'input',[],'latency',[],'group',[], ...
    'respFrac',nan(1,3),'respFracPre',nan(1,3),'nPerGroup',zeros(1,3));
M = [];
for j = numel(W.matrices):-1:1
    if ~isempty(W.matrices{j}), M = W.matrices{j}; X.presentation = W.presentations(j); break; end
end
if isempty(M), return; end
M(~isfinite(M)) = 0;
lw = S.latencyWindowMs;
nPC = T.n(1);
allAsm = unique(cell2mat(cellfun(@(a) a(:), T.assemblies(:), 'UniformOutput', false)));
inp = []; lat = []; grp = []; latPre = [];
for k = 1:numel(T.trials)
    tr = T.trials(k);
    c = tr.cue(:);
    others = setdiff((0:nPC-1)',c);
    inp = [inp; sum(M(others+1,c+1),2)]; %#ok<AGROW>
    t = T.spikes(:,2) - tr.onsetMs; id = T.spikes(:,1);
    lat = [lat; first_spike(t,id,lw,nPC,others)]; %#ok<AGROW>
    latPre = [latPre; first_spike(t,id,lw-diff(lw),nPC,others)]; %#ok<AGROW>  % same-length pre-cue window
    g = 3*ones(numel(others),1);
    g(ismember(others,allAsm)) = 2;
    g(ismember(others,tr.assembly(:))) = 1;
    grp = [grp; g]; %#ok<AGROW>
end
X.ok = true; X.input = inp; X.latency = lat; X.group = grp;
for g = 1:3
    s = grp==g;
    X.nPerGroup(g) = sum(s);
    if any(s)
        X.respFrac(g) = mean(isfinite(lat(s)));
        X.respFracPre(g) = mean(isfinite(latPre(s)));
    end
end
end

function L = first_spike(t,id,w,nPC,ids)
sel = t>=w(1) & t<w(2) & id<nPC;
L = nan(numel(ids),1);
if ~any(sel), return; end
f = accumarray(id(sel)+1, t(sel), [nPC 1], @min, NaN);
L = f(ids+1);
end
