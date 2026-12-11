function S = figure2_settings()
%FIGURE2_SETTINGS Settings of the storage figure.
% Copyright (c) 2026 Ribka Tiruneh. MIT License (see LICENSE).
S = struct();

S.trialDir  = '';
S.weightDir = '';
S.sweepRoot = '';        % optional folder of runs at other cue fractions (trained network)
S.untrainedSweepRoot = ''; % optional runs of the same tests on the untrained network (panel D ii)
S.untrainedDir      = ''; % 'before training' (S.panelD2 = 'beforeAfter'): partial-cue test run on the untrained network
S.trainingRoots     = {}; % folders with runs of the same protocol after other numbers of training presentations
S.inferCues         = 'untrained'; % take each trial's cue from the spikes: 'untrained' runs only, 'all', or 'none'
S.cueInferWindowMs   = [];        % [] = [0, cue duration + 20] ms after the computed onset
S.outDir    = fullfile(pwd,'outputs');

S.populationSizes = [];  % [] = read config, else infer from network_final.dat
S.populationNames = {'Pyramidal','Basket','MFA_ORDEN'};
S.assumeContiguousAssemblies = false;  % only if pattern files are missing
S.assemblySize   = 20;
S.numPatterns    = 3;
S.cueFraction    = 0.5;
S.patternSettleMs = 1000;
S.stimDurationMs = 20;
S.numSpikes      = 20;
S.stepDurationMs = 1;
S.interStimulusMs = 210;

S.exampleTrial   = 'median';   % 'median', or [pattern repetition], e.g. [1 1]
S.patternIndex   = 1;          % kept for compatibility (used if exampleTrial is numeric)
S.repetition     = 1;
S.dropSilentTrials = true;     % drop presentations with no recorded spikes at all

S.snapshotFiles = struct();    % optional explicit files, e.g. S.snapshotFiles.p020='x.dat'
S.checkpoints   = [0 20 40 50];% heatmaps
S.evolutionCheckpoints = 'auto'; % 'auto' = every network_pres_N.dat found, or a vector
S.weightNeuronsShown = Inf;    % Inf = all PCs; stored assemblies first, then background PCs
S.weightNaNColor = [1 1 1];    % colour of absent synapses in panel A (white)
S.weightColormap = 'blue';     % 'blue' (single hue, light = weak, dark = strong), 'viridis' or 'jet'

S.preferBinarySpikeReaders = true;   % spike_p/b/o_partial.dat before text exports

S.fullRasterWindowMs = [-50 200];
S.zoomWindowMs       = [-10 60];  % zoom of panel C: recruitment happens within ~40 ms
S.recruitWindowMs    = [-50 200];
S.ioWindowMs         = [0 200];   % panel B time axis
S.ioBinMs            = 5;         % panel B bin width
S.ioNormPercentile   = 100;       % panel B colour scale: 100 = max rate; e.g. 99 stops the cued PCs washing out the rest
S.recruitStepMs      = 1;
S.cueOnsetOffsetMs   = 0;      % extra shift added to the cue onset. The onset already includes the start-up pulse
S.activityWindowMs   = 10;     % trailing window: a neuron is "active" at t if it spiked in (t-10, t]
S.retrievalWindowMs  = [10 20];% response window for the output pattern, PCC and success
S.chanceWindowMs     = [];     % [] = same length immediately before cue onset
S.ciLevel            = 0.95;

S.minUncuedActiveFraction    = 0.50;
S.maxNonTargetActiveFraction = 0.10;
S.successNeedsNonTargetControl = true;
S.offTargetRelativeToBaseline = false; % true: off-target limit applies to (window - pre-cue) activity
S.minTrialsForCI = 5;          % below this, the time-course panel shows single trials instead of a CI band
S.latencyWindowMs = [0 60];    % panel D(ii): first-spike latency is searched in this window after cue onset
S.panelDMode = 'training';     % bottom row: 'training' = reconstruction against training presentations (S.trainingRoots);
S.panelD2 = 'training';        % only for 'mechanism', panel (ii): 'training' | 'beforeAfter' (paired PCC before vs

S.nNonTargetRaster   = Inf;    % non-target PCs shown in the raster (Inf = all)
S.nMfaRaster         = Inf;    % MFA-ORDEN cells shown in the raster (Inf = all)
S.sequenceRaster     = true;   % panel C: whole test phase of one repetition (all patterns)
S.sequencePreMs      = 50;     % ms shown before the first cue
S.sequencePostMs     = 200;    % ms shown after the last cue
S.rasterDotSize      = [5 9];  % [full raster dot size, (unused)]; raise the first for bigger dots
S.zoomTickWidth      = 0.9;    % line width of spike ticks in the zoom
S.zoomNonTarget      = 30;     % non-target PCs shown in the zoom (target assembly is shown in full)
S.nOtherAssemblyMap  = 10;     % other-assembly PCs shown in panel D columns
S.nNonTargetMap      = 20;     % background PCs shown in panel D columns
S.figureSizeCm = [18.3 17];    % double-column journal width
S.fontName     = 'Times New Roman';
S.fontSize     = 7;
S.pngDPI   = 400;
S.writePDF = true;
S.writeSVG = true;
S.writePNG = true;
end
