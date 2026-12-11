function [T,report] = infer_cues(T,S)
%INFER_CUES Take each trial's cue from the spikes instead of the cue file.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
nPC = T.n(1);
win = [0 T.cueDurationMs + 20];
if isfield(S,'cueInferWindowMs') && numel(S.cueInferWindowMs)==2, win = S.cueInferWindowMs; end
report = {};
id = T.spikes(:,1);
for k = 1:numel(T.trials)
    tr = T.trials(k);
    t = T.spikes(:,2) - tr.onsetMs;
    sel = id < nPC & t >= win(1) & t < win(2);
    cnt = accumarray(id(sel)+1,1,[nPC 1]);
    nC = numel(tr.cue);

    [~,o] = sort(cnt,'descend');
    top = o(1:nC) - 1;                               % the nC most active PCs
    ov = cellfun(@(a) numel(intersect(a(:),top)), T.assemblies);
    [~,a] = max(ov);
    asm = T.assemblies{a}(:);
    [cs,oa] = sort(cnt(asm+1),'descend');
    cue = sort(asm(oa(1:nC)));                       % the nC most active members
    lowest = cs(nC);
    nextUp = 0; if numel(cs) > nC, nextUp = cs(nC+1); end
    isClear = lowest >= 3 && lowest >= 1.5*max(nextUp,1);
    sameAsm = isequal(sort(asm),sort(tr.assembly(:)));

    if ~isClear
        if all(ismember(tr.cue(:),asm))
            report{end+1} = sprintf(['  slot %d rep %d: cue not clearly visible in the spikes ' ...
                '(%d vs %d spikes); cue file kept'],tr.pattern,tr.repetition,lowest,nextUp); %#ok<AGROW>
            cue = tr.cue(:);
        else
            report{end+1} = sprintf(['  slot %d rep %d: UNCERTAIN, cue not clearly visible (%d vs %d ' ...
                'spikes) and the file cue is not in the presented assembly; most active members used'], ...
                tr.pattern,tr.repetition,lowest,nextUp); %#ok<AGROW>
        end
    else
        if isequal(cue(:),sort(tr.cue(:))) && sameAsm
            msg = 'matches the cue file';
        else
            msg = sprintf('corrected, %d of %d cued PCs differ from the file',numel(setdiff(cue,tr.cue)),nC);
            if ~sameAsm, msg = sprintf('%s; presented assembly is pattern %d of the file',msg,a); end
        end
        report{end+1} = sprintf('  slot %d rep %d: %s (cued PCs >= %d spikes, next member %d)', ...
            tr.pattern,tr.repetition,msg,lowest,nextUp); %#ok<AGROW>
    end
    T.trials(k).cue = cue(:);
    T.trials(k).assembly = asm;
end
end
