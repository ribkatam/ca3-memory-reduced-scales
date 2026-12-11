function result = build_figure2(S)
%BUILD_FIGURE2 Weight panel of the storage figure from recorded CARLsim outputs.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
if nargin < 1, S = figure2_settings(); end
if isempty(S.trialDir), error('CA3:Path','Set S.trialDir to your CARLsim results folder.'); end
if isempty(S.weightDir), S.weightDir = S.trialDir; end
if ~isfolder(S.outDir), mkdir(S.outDir); end

trial = ca3fig2.load_run(S.trialDir,S);
W     = ca3fig2.load_weights(S,trial.n(1),trial.assemblies);
runs  = ca3fig2.collect_runs(trial,S);
if isfield(S,'untrainedDir') && ~isempty(S.untrainedDir) && ~any(strcmp({runs.folder},S.untrainedDir))
    U = ca3fig2.load_run(S.untrainedDir,S);      % before-training test (panel B)
    if ~isequal(U.n,trial.n), error('CA3:Untrained','S.untrainedDir has different population sizes.'); end
    U.condition = 'untrained';
    if numel(U.trials) < numel(trial.trials)
        warning('CA3:UntrainedTrials',['The untrained run has %d test presentation(s), the trained run %d. ' ...
            'Check num_patterns and max_presentation_test in %s, and whether the run finished.'], ...
            numel(U.trials),numel(trial.trials),S.untrainedDir);
    end
    runs(end+1) = U;
end
mode = 'untrained'; if isfield(S,'inferCues') && ~isempty(S.inferCues), mode = lower(S.inferCues); end
cueReport = {};
for r = 1:numel(runs)
    if strcmp(mode,'all') || (strcmp(mode,'untrained') && strcmpi(runs(r).condition,'untrained'))
        [runs(r),rep] = ca3fig2.infer_cues(runs(r),S);
        cueReport = [cueReport, {sprintf('%s run: %s',runs(r).condition,runs(r).folder)}, rep]; %#ok<AGROW>
    end
end
if ~isempty(cueReport), fprintf('Cue check (from spikes):\n%s\n',strjoin(cueReport,'\n')); end
trial = runs(1);
R     = ca3fig2.analyze(trial,runs,S);
R.cueReport = cueReport;
R.cueDurationMs = trial.cueDurationMs;
R.inputLatency = ca3fig2.input_vs_latency(trial,W,S);   % panel D(ii)
fig   = ca3fig2.plot_figure(trial,W,R,S);
embedded = isfield(S,'parent') && ~isempty(S.parent);   % drawn into a panel of a combined figure
if ~embedded
    set(fig,'WindowStyle','normal','Units','centimeters');
    set(fig,'Position',[1 1 S.figureSizeCm]);   % enforce print size before export
end
drawnow;
if isfinite(R.cueLatencyMs) && R.cueLatencyMs > 3
    warning('CA3:CueLatency',['Cued PCs first fire %.1f ms after the computed cue onset. ' ...
        'If the stimulus really starts later, set S.cueOnsetOffsetMs (see README).'],R.cueLatencyMs);
end

outbase = fullfile(S.outDir,'Figure_2_CA3_Retrieval');
if isfield(S,'outBase') && ~isempty(S.outBase), outbase = S.outBase; end
hasEG = exist('exportgraphics','file')==2;
if embedded, S.writePNG = false; S.writePDF = false; S.writeSVG = false; end   % the combined figure is exported once
if S.writePNG
    if hasEG, exportgraphics(fig,[outbase '.png'],'Resolution',S.pngDPI);
    else, print(fig,[outbase '.png'],'-dpng',sprintf('-r%d',S.pngDPI)); end
end
if S.writePDF
    if hasEG, exportgraphics(fig,[outbase '.pdf'],'ContentType','vector');
    else, print(fig,[outbase '.pdf'],'-dpdf','-painters'); end
end
if S.writeSVG
    print(fig,[outbase '.svg'],'-dsvg','-painters');
end
Ssave = S; if isfield(Ssave,'parent'), Ssave.parent = []; end
save([outbase '_analysis.mat'],'trial','W','R','Ssave');
write_summary([outbase '_analysis.txt'],trial,W,R,S,runs);
write_caption([outbase '_caption.txt'],trial,W,R,S);

result = struct('png',[outbase '.png'],'pdf',[outbase '.pdf'],'svg',[outbase '.svg'], ...
    'analysis',[outbase '_analysis.mat'],'caption',[outbase '_caption.txt'], ...
    'missingWeightCheckpoints',W.missing,'cueFractions',R.fracs,'nTrials',numel(R.trials));
end

function write_summary(file,trial,W,R,S,runs)
fid = fopen(file,'w');
if fid < 0, return; end
c = onCleanup(@() fclose(fid));
fprintf(fid,'Figure 2 from recorded CARLsim outputs\n');
fprintf(fid,'Run folder: %s\n',trial.folder);
fprintf(fid,'Population sizes (PC, basket, MFA-ORDEN): %d %d %d\n',trial.n);
fprintf(fid,'Assembly/cue source: %s\n',trial.membershipSource);
fprintf(fid,'Patterns: %d, test repetitions: %d, trials analysed in this run: %d\n', ...
    trial.nPatterns,trial.nRepetitions,numel(trial.trials));
fprintf(fid,'Runs analysed (incl. sweep): %d\n',numel(runs));
fprintf(fid,'Cue duration: %g ms; response window [%g, %g) ms; chance window [%g, %g) ms\n', ...
    trial.cueDurationMs,R.retrievalWindowMs,R.chanceWindowMs);
fprintf(fid,'Cue onset offset applied: %g ms; median first-spike latency of cued PCs: %.1f ms\n', ...
    S.cueOnsetOffsetMs,R.cueLatencyMs);
fprintf(fid,'Example trial: pattern %d, repetition %d (%s)\n', ...
    R.example.pattern,R.example.repetition,R.exampleRule);
fprintf(fid,'\nWeight snapshots:\n');
for j = 1:numel(W.presentations)
    if isempty(W.sources{j}), s = 'MISSING'; else, s = W.sources{j}; end
    fprintf(fid,'  p=%d: %s\n',W.presentations(j),s);
end
E = W.evolution;
fprintf(fid,'\nWeight evolution (presentation: within mean, other mean):\n');
for j = 1:numel(E.presentations)
    fprintf(fid,'  %3d: %.4g  %.4g\n',E.presentations(j),E.withinMean(j),E.otherMean(j));
end
if isfield(R,'cueReport') && ~isempty(R.cueReport)
    fprintf(fid,'\nCue check (cue taken from the spikes, S.inferCues = %s):\n%s\n',S.inferCues,strjoin(R.cueReport,'\n'));
end
P = R.paired;
fprintf(fid,'\nBefore/after pairing (panel D ii): %d of %d trained trials paired; %d untrained trials at this cue fraction, %d unpaired\n', ...
    sum(isfinite(P.pre)),numel(P.post),P.nUntrained,P.nUnpairedUntrained);
fprintf(fid,'\nPer-trial measures (asm = presented assembly):\n');
fprintf(fid,'  run cond      train pat asm rep cueFrac  recall chance otherAsm backgr nonTgt nonTgtPre  PCC   PCCcue PCCnoncued recon%%  latency success\n');
for k = 1:numel(R.trials)
    x = R.trials(k);
    fprintf(fid,'  %3d %-9s %5g %3d %3d %3d  %.2f    %.2f   %.2f   %.2f     %.2f   %.2f   %.2f      %5.2f  %5.2f  %5.2f      %6.1f  %5.1f   %g\n', ...
        x.run,runs(x.run).condition,x.presentations,x.pattern,x.asm,x.repetition,x.cueFraction,x.uncuedRecall,x.uncuedChance, ...
        x.otherAsmActive,x.backgroundActive,x.nonTargetActive,x.nonTargetChance, ...
        x.pcc,x.pccCue,x.pccExcl,x.recon,x.cueLatency,x.success);
end
fprintf(fid,'\nRun folders:\n');
for k = 1:numel(runs), fprintf(fid,'  %3d %-9s %s\n',k,runs(k).condition,runs(k).folder); end
fprintf(fid,'\nAt the example cue fraction, trained runs (n = %d trials from %d run(s)):\n',numel(R.pcc),R.nSeedRuns);
fprintf(fid,'  reconstruction (%%): mean %.1f, median %.1f, min %.1f, max %.1f\n', ...
    nanmean_(R.recon),nanmed(R.recon),min(R.recon(isfinite(R.recon))),max(R.recon(isfinite(R.recon))));
fprintf(fid,'  off-target PCs active (%%): mean %.2f\n',100*nanmean_(R.offTarget));
fprintf(fid,'  median PCC: cue %.3f, output %.3f, non-cued %.3f\n', ...
    nanmed(R.pccCue),nanmed(R.pcc),nanmed(R.pccExcl));
fprintf(fid,'\nAssembly specificity (rows: cued assembly; columns: assemblies 1..%d, other PCs; n trials per row: %s):\n', ...
    size(R.spec,1),mat2str(R.specN(:)'));
for q = 1:size(R.spec,1), fprintf(fid,'  %s\n',sprintf('%6.3f ',R.spec(q,:))); end
fprintf(fid,'\nReconstruction against training presentations (mean over trials):\n');
for j = 1:numel(R.training.presentations)
    fprintf(fid,'  %3g presentations: reconstruction %6.1f%%, uncued recalled %5.1f%%, off-target %5.2f%%, n = %d trials from %d run(s)\n', ...
        R.training.presentations(j),nanmean_(R.training.recon{j}),nanmean_(R.training.recall{j}), ...
        nanmean_(R.training.offTarget{j}),numel(R.training.recon{j}),R.training.nRuns(j));
end
fprintf(fid,'  before training (n = %d): output %.3f, non-cued %.3f\n', ...
    numel(R.pccPre),nanmed(R.pccPre),nanmed(R.pccExclPre));
fprintf(fid,'  median uncued recall %.3f vs chance %.3f\n',nanmed(R.recall),nanmed(R.chance));
fprintf(fid,'\nCompletion versus cue fraction:\n');
for j = 1:numel(R.fracs)
    fprintf(fid,'  %.2f: %.3f [%.3f, %.3f], n = %d trials from %d run(s)\n', ...
        R.fracs(j),R.success(j),R.ciLow(j),R.ciHigh(j),R.nTrials(j),R.nRuns(j));
end
fprintf(fid,['\nNOTE: PCC = Pearson correlation between the binary response (a PC is active when it fires at ' ...
    'least once in the response window) and the binary stored assembly, over all PCs (Methods, memory_metrics.py). ' ...
    'Reconstruction = 100*(PCC - PCCcue)/(1 - PCCcue). Success is a descriptive rule (uncued active >= %.2f and ' ...
    'non-target active <= %.2f). Trials from one run share one network, so their spread describes ' ...
    'trial-to-trial variability; runs with different seeds differ in background noise and cue order.\n'], ...
    S.minUncuedActiveFraction,S.maxNonTargetActiveFraction);
end

function write_caption(file,trial,W,R,S)
fid = fopen(file,'w');
if fid < 0, return; end
c = onCleanup(@() fclose(fid));
tr = R.exampleTrial;
nA = numel(tr.assembly); nC = numel(tr.cue);
fprintf(fid,'Storage and completion in the reduced CA3 network.\n');
E = W.evolution;
fprintf(fid,['(A) Recurrent pyramidal-to-pyramidal (PC) synaptic weights during training, after %s ' ...
    'presentations of the full assemblies. Rows are postsynaptic and columns presynaptic neurons, ordered by ' ...
    'assembly; white marks absent synapses. All maps share one colour scale. Right: mean weight (+/- SD across ' ...
    'synapses) between PCs of the same assembly and for all other PC-to-PC synapses.'],join_nums(W.presentations));
if ~isempty(E.presentations)
    fprintf(fid,' After %d presentations: %.2f within assemblies, %.2f elsewhere.',E.presentations(end), ...
        E.withinMean(end),E.otherMean(end));
end
fprintf(fid,'\n');
fprintf(fid,['(B) Spike raster of one test repetition (%d of %d assembly PCs cued, %g ms cue): cued and uncued ' ...
    'PCs of each pattern, PCs outside all assemblies, basket and MFA-ORDEN interneurons. Blue shading marks the ' ...
    'cue. Right: %g to %g ms around the cue of pattern %d; darker shading marks the response window ' ...
    '(%g to %g ms).\n'],nC,nA,trial.cueDurationMs,S.zoomWindowMs,R.example.pattern,R.retrievalWindowMs);
pmode = 'training'; if isfield(S,'panelDMode') && ~isempty(S.panelDMode), pmode = lower(S.panelDMode); end
mech = strcmp(pmode,'mechanism');
d2 = 'training'; if isfield(S,'panelD2') && ~isempty(S.panelD2), d2 = lower(S.panelD2); end
if strcmp(pmode,'training')
    Tn = R.training;
    fprintf(fid,['(C) Reconstruction against the number of training presentations. A PC counts as active when it ' ...
        'fires in the response window (%g to %g ms after cue onset); reconstruction = (PCC - PCC of the cue alone) ' ...
        '/ (1 - PCC of the cue alone), with PCC the Pearson correlation between the active PCs and the stored ' ...
        'assembly. Right: uncued PCs of the cued assembly and PCs outside it that fired. Dots: test presentations ' ...
        '(seed x pattern); lines: means. Mean reconstruction:'],R.retrievalWindowMs);
    for j = 1:numel(Tn.presentations)
        fprintf(fid,' %.0f%% after %g',nanmean_(Tn.recon{j}),Tn.presentations(j));
        if j < numel(Tn.presentations), fprintf(fid,','); end
    end
    fprintf(fid,' presentation(s).\n');
elseif mech
    fprintf(fid,['(C) (i) Assembly specificity: fraction of the PCs of each assembly (columns; for the cued assembly, ' ...
        'its uncued PCs; last column, PCs outside all assemblies) that fired in the response window, for each cued ' ...
        'assembly (rows). Mean of %s presentation(s) per row from %d run(s). '],mat2str(unique(R.specN(:)')),R.nSeedRuns);
    if strcmp(d2,'latency')
        fprintf(fid,['(ii) Summed weight from the cued PCs against first-spike latency (%g to %g ms) for every ' ...
            'non-cued PC and presentation.\n'],S.latencyWindowMs);
    elseif strcmp(d2,'training')
        Tn = R.training;
        fprintf(fid,['(ii) Reconstruction against the number of training presentations. A PC counts as active when ' ...
            'it fires in the response window; reconstruction = (PCC - PCC of the cue alone) / (1 - PCC of the cue ' ...
            'alone), with PCC the Pearson correlation between the active PCs and the stored assembly. Right: uncued ' ...
            'PCs of the cued assembly and PCs outside it that fired. Dots: test presentations; lines: means. Mean ' ...
            'reconstruction:']);
        for j = 1:numel(Tn.presentations)
            fprintf(fid,' %.0f%% after %g',nanmean_(Tn.recon{j}),Tn.presentations(j));
            if j < numel(Tn.presentations), fprintf(fid,','); end
        end
        fprintf(fid,' presentation(s).\n');
    else
        P = R.paired; d = P.postExcl - P.preExcl; d = d(isfinite(d));
        fprintf(fid,['(ii) Pearson correlation (PCC) between the active PCs in the response window and the stored ' ...
            'pattern, for the same partial cue before and after training; lines join the same pattern and ' ...
            'repetition, bars are medians. Left: all PCs (dashed: the cue alone, %.2f); right: non-cued PCs only. ' ...
            'Before training: output %.2f, non-cued %.2f (median of %d); after training: output %.2f, non-cued ' ...
            '%.2f (median of %d); median paired change in non-cued PCC %+.2f (n = %d pairs).\n'], ...
            nanmed(P.cue),nanmed(P.pre),nanmed(P.preExcl),sum(isfinite(P.pre)),nanmed(P.post), ...
            nanmed(P.postExcl),sum(isfinite(P.post)),nanmed(d),numel(d));
    end
else
    fprintf(fid,['(C) (i) Fraction of each group with at least one spike in a trailing %g ms window (n = %d ' ...
        'presentations at a %.0f%% cue; %s). The black bar marks the response window. (ii) Probability of ' ...
        'completion against cue fraction with Wilson %g%% intervals. A presentation counts as completed when at ' ...
        'least %.0f%% of uncued assembly PCs and at most %.0f%% of non-target PCs spike in the response window.\n'], ...
        S.activityWindowMs,R.nTimeTrials,100*R.example.cueFraction, ...
        ci_text(R.nTimeTrials,S),100*S.ciLevel,100*S.minUncuedActiveFraction,100*S.maxNonTargetActiveFraction);
end
end

function s = ci_text(n,S)
if n >= S.minTrialsForCI, s = sprintf('mean and %g%% CI',100*S.ciLevel);
else, s = 'mean with single trials'; end
end

function s = join_nums(v)
s = sprintf('%d, ',v); s = s(1:end-2);
k = find(s==',',1,'last');
if ~isempty(k), s = [s(1:k-1) ' and' s(k+1:end)]; end
end

function m = nanmed(x)
x = x(isfinite(x));
if isempty(x), m = NaN; else, m = median(x); end
end

function m = nanmean_(x)
x = x(isfinite(x));
if isempty(x), m = NaN; else, m = mean(x); end
end
