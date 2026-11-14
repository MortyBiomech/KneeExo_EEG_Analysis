%RUN_FIGURE5  Figure 5. Parieto-occipital power follows knee speed, not effort or error.
%
%   Three panels in two rows, left parieto-occipital cluster (C.cluster in
%   coupling_config).
%
%     a  Mean cyclic waveforms over the movement cycle. Knee speed, the
%        magnitude of angular velocity, in deg/s (left axis), theta and alpha
%        power in dB relative to each participant's baseline (right axis).
%        Group mean +/- s.e.m. across participants.
%     b  The same power with the EMG envelopes of the knee extensors (vastus
%        medialis, rectus femoris) and flexors (gastrocnemius, biceps femoris),
%        each normalised to its maximum per participant (left axis).
%     c  Worst against best quarter of cycles, ranked by mean tracking error
%        WITHIN each trial: error, theta and alpha. Group mean +/- s.e.m.;
%        black bars = significant clusters, as in the Fig. 3/4 strips.
%
%   Cycles of familiarisation trials (score 0) are excluded from every panel,
%   as they are from the screened behavioural table. The kinematics and EMG
%   of the cycles come from build_figure5_kinematics (cached in data/derived).
%
%   Supplementary figure, written beside it: for theta and alpha, the
%   correlation ACROSS CYCLES between tracking error at one phase and power at
%   the same phase plus a lag (up to MAX_LAG_PCT of the cycle), signals centred
%   within trial; group mean r in the ERSP colormap, significant clusters
%   outlined in the Fig. 3/4 mask colour.
%
%   Style follows Figures 3 and 4 (ersp_params p.plot): typography, line
%   weights, box on, event ticks and labels, grey dashed FlxE/ExtS line.
%
%   Data, identical for all panels
%     power   |z|^2 of the cluster component from S<n>.icatimef, cropped as in
%             compute_cluster_ersp, cycle-level QC per condition with
%             flag_bad_trials (p.qc settings of ersp_params), shared baseline per
%             frequency (mean over the three condition averages and the whole
%             cycle), dB, band average (theta 4-<8 Hz, alpha 8-<14 Hz). This is
%             the Figure 3/4 pipeline kept at cycle level.
%     error   absolute knee tracking error (deg) of the same cycle, through the
%             epoch pairing map of the coupling analysis.
%     cycles  the first SKIP_FIRST_CYCLES cycles of each trial are excluded,
%             because tracking error is elevated while the participant locks on
%             to the target (tracking_error_within_trial.m); cycles of trials
%             with score 0 (familiarisation) are excluded as well.
%     speed, EMG   build_figure5_kinematics.m, for the very same cycles.
%
%   Statistics
%     Cluster-based permutation test by sign flipping across participants
%     (t at every point, clusters of |t| above the two-sided threshold, cluster
%     mass against the maximum-mass null; 4-connected in the map). Method:
%     Maris and Oostenveld (2007), J Neurosci Methods 164, 177-190, cited from
%     memory, not re-checked here.
%
%   Usage. Save in code/figures/, open, press Run. The cycle-level data are
%   cached in data/derived; set USE_CACHE = false to rebuild them from the
%   .icatimef files. PLOT_ONLY = true redraws the main figure from the saved
%   figure5_results.mat (layout work) and skips the statistics, the
%   supplementary maps and the QC figures; the stats report is left as it is.
%   CLUSTER = '' analyses the cluster of coupling_config (the left
%   parieto-occipital cluster, the manuscript's Figure 5) and writes to
%   Figure5/; any other cluster name, e.g. 'Right_Parieto_Occipital', is
%   analysed the same way and written to Figure5/<cluster>/, with its own
%   caches in data/derived.
%
%   Outputs
%     <cfg.figures>/Figure5/figure5_parieto_occipital.{pdf,png,eps,svg}
%     <cfg.figures>/Figure5/figureS_figure5_phase_lag_maps.{pdf,png}
%     <cfg.figures>/Figure5/figure5_stats_report.txt
%     <cfg.figures>/Figure5/qc/figure5b_per_participant_{err,theta,alpha}.{pdf,png}
%     data/derived/figure5_cycles_<cluster>.mat
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figure5');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);
p = ersp_params();

%% Settings
CLUSTER           = '';       % '' = the cluster of coupling_config (left PO), written to Figure5/; e.g. 'Right_Parieto_Occipital' goes to Figure5/<cluster>/
USE_CACHE         = true;     % reuse the cycle-level data if the settings match
PLOT_ONLY         = false;    % redraw the main figure from figure5_results.mat only
APPLY_QC          = true;
SKIP_FIRST_CYCLES = 2;
QUANT             = 0.25;     % worst and best quarter (panel b)
MIN_CYCLES        = 4;        % a trial needs this many cycles to be ranked (panel b)
ERR_YMAX          = 18;       % panel b, top of the tracking error axis (deg)
MAX_LAG_PCT       = 25;       % lag range of the supplementary maps, % of cycle
N_PERM            = 5000;
ALPHA_CLUSTER     = 0.05;
RNG_SEED          = 2026;
TRANS_PCT         = 50;       % flexion to extension transition on the cycle axis

BANDS     = C.bands;          % theta [4 8], alpha [8 14]
bandNames = fieldnames(BANDS);
nCond     = numel(C.conditions);
rs        = RandStream('twister', 'Seed', RNG_SEED);

if ~isempty(CLUSTER) && ~strcmp(CLUSTER, C.cluster)   % another cluster, same analysis, own folder
    C.cluster           = CLUSTER;
    C.files.precomputed = fullfile(cfg.derived, sprintf('figure5_coupling_%s.mat', C.cluster));
    C.files.figureName  = sprintf('figure5_%s', lower(C.cluster));
    C.files.figureDir   = fullfile(C.files.figureDir, C.cluster);
    C.files.statsReport = fullfile(C.files.figureDir, 'figure5_stats_report.txt');
    C.settings.cluster  = C.cluster;
end
figDir = C.files.figureDir;                         % <cfg.figures>/Figure5[/<cluster>]
if exist(figDir, 'dir') ~= 7, mkdir(figDir); end
cacheFile = fullfile(cfg.derived, sprintf('figure5_cycles_%s.mat', C.cluster));
kinFile   = fullfile(cfg.derived, sprintf('figure5_kinematics_%s.mat', C.cluster));
resFile   = fullfile(figDir, 'figure5_results.mat');
settings  = struct('version', 2, 'cluster', C.cluster, 'APPLY_QC', APPLY_QC, ...
    'SKIP_FIRST_CYCLES', SKIP_FIRST_CYCLES, 'bands', BANDS);

if PLOT_ONLY
    fprintf('PLOT_ONLY: Steps 1-3 skipped, main figure redrawn from %s\n', resFile);
    R = load(resFile, 'W', 'Atop', 'Abot', 'Tb', 'x', 'xEdge');
    W = R.W; Atop = R.Atop; Abot = R.Abot; Tb = R.Tb; x = R.x; xEdge = R.xEdge;
else

fid = fopen(fullfile(figDir, 'figure5_stats_report.txt'), 'w');
say = @(varargin) emit([1 fid], varargin{:});
if fid > 0, cleanupReport = onCleanup(@() fclose(fid)); end
say('Figure 5, %s, written %s\n', strrep(C.cluster, '_', ' '), ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
say('QC %s; first %d cycles of each trial excluded; cycles of score-0 trials excluded; %d sign flips per test\n\n', ...
    ternary(APPLY_QC, 'on', 'off'), SKIP_FIRST_CYCLES, N_PERM);


%% ===========================================================================
%  Step 1. Cycle-level data (cached)
%  ===========================================================================
D = [];
if USE_CACHE && exist(cacheFile, 'file') == 2
    cached = load(cacheFile, 'D', 'settings', 'axisInfo');
    if isequaln(cached.settings, settings)
        fprintf('Step 1/4  Using the cached cycle-level data in %s\n', cacheFile);
        D = cached.D; axisInfo = cached.axisInfo;
    else
        fprintf('Step 1/4  Cache built with other settings, rebuilding.\n');
    end
end
if isempty(D)
    fprintf('Step 1/4  Building cycle-level data from the .icatimef files ...\n');
    [D, axisInfo] = build_cycle_data(C, p, BANDS, APPLY_QC, SKIP_FIRST_CYCLES);
    save(cacheFile, 'D', 'settings', 'axisInfo', '-v7.3');
    fprintf('          cached in %s\n', cacheFile);
end
nP    = numel(D);
pct   = axisInfo.pct;
x     = (pct - pct(1)) / (pct(end) - pct(1)) * 100;           % 0-100 axis
xEdge = (100*axisInfo.warpFrac - pct(1)) / (pct(end) - pct(1)) * 100;
nT    = numel(x);
sigs  = [{'err'}, bandNames(:).'];

% Kinematics and EMG of the same cycles, then drop the cycles of
% familiarisation trials (score 0) from D and K alike.
fprintf('Step 1/4  Kinematics and EMG of the same cycles ...\n');
K = build_figure5_kinematics(D, C, cfg, axisInfo, 'TransPct', TRANS_PCT, ...
    'CacheFile', kinFile, 'UseCache', USE_CACHE);
nZero = zeros(1, nP);
for si = 1:nP
    keep = K(si).score > 0;
    nZero(si) = sum(~keep);
    D(si) = subset_rows(D(si), keep);
    K(si) = subset_rows(K(si), keep);
end
say('Participants %d (%s); cycles per participant %s\n', nP, ...
    strjoin(arrayfun(@(d) sprintf('S%d', d.subject), D, 'UniformOutput', false), ' '), ...
    mat2str(arrayfun(@(d) size(d.err, 1), D)));
say('Cycles of score-0 trials removed per participant %s\n', mat2str(nZero));
say('Median cycle duration per participant (ms) %s\n', mat2str(round(arrayfun(@(k) median(k.durationMs), K))));
say('Knee extensors %s; knee flexors %s; no EMG for %s\n\n', strjoin(cfg.muscles(K(1).extIdx), ', '), ...
    strjoin(cfg.muscles(K(1).flxIdx), ', '), ...
    strjoin(arrayfun(@(k) sprintf('S%d', k.subject), K(arrayfun(@(k) all(isnan(k.emg(:))), K)), 'UniformOutput', false), ' '));


%% ===========================================================================
%  Step 2. Panel a, mean waveforms; panel b, worst against best quarter
%  ===========================================================================
fprintf('Step 2/4  Panels a and b ...\n');
for g = 1:numel(sigs)
    W.(sigs{g})     = nan(nP, nT);
    Atop.(sigs{g})  = nan(nP, nT);
    Abot.(sigs{g})  = nan(nP, nT);
    trT.(sigs{g})   = cell(nP, 1);   % per-trial worst curves, for the per-participant QC figure
    trB.(sigs{g})   = cell(nP, 1);   % per-trial best curves
end
% Power: averages over cycles are taken on LINEAR power relative to baseline
% and converted to dB afterwards (log of the mean), exactly as in Figures 3
% and 4, so the curves sit around 0 dB and match Figure 4. Averaging per-cycle
% dB (mean of the log) would bias every curve downwards by roughly 2.5 dB:
% single-cycle power of a narrow band is close to exponentially distributed,
% and for an exponential variable E[10 log10 X] = 10 log10 E[X] - 10*gamma/ln(10)
% with gamma = 0.577 (Euler-Mascheroni), i.e. -2.51 dB. Tracking error is
% averaged as it is.
src  = struct('err', 'err');
for b = 1:numel(bandNames), src.(bandNames{b}) = [bandNames{b} '_lin']; end
isPow = @(g) ~strcmp(g, 'err');
for si = 1:nP
    d = D(si);
    for g = 1:numel(sigs)                       % panel a, conditions weighted equally
        perCond = cell2mat(arrayfun(@(c) mean(d.(src.(sigs{g}))(d.cond == c, :), 1), ...
            C.conditions(:), 'UniformOutput', false));
        if isPow(sigs{g}), perCond = 10*log10(perCond); end
        W.(sigs{g})(si, :) = mean(perCond, 1);
    end
    accT = struct(); accB = struct();
    for g = 1:numel(sigs), accT.(sigs{g}) = []; accB.(sigs{g}) = []; end
    for c = 1:nCond                             % panel b
        inC = find(d.cond == C.conditions(c));
        cT = struct(); cB = struct();
        for g = 1:numel(sigs), cT.(sigs{g}) = []; cB.(sigs{g}) = []; end
        for u = unique(d.trial(inC)).'
            k = inC(d.trial(inC) == u);
            if numel(k) < MIN_CYCLES, continue, end
            [~, o] = sort(mean(d.err(k, :), 2));
            nq = max(1, floor(QUANT * numel(k)));
            bot = k(o(1:nq)); top = k(o(end-nq+1:end));
            for g = 1:numel(sigs)
                vT = mean(d.(src.(sigs{g}))(top, :), 1);
                vB = mean(d.(src.(sigs{g}))(bot, :), 1);
                cT.(sigs{g})(end+1, :) = vT;
                cB.(sigs{g})(end+1, :) = vB;
                if isPow(sigs{g}), vT = 10*log10(vT); vB = 10*log10(vB); end
                trT.(sigs{g}){si}(end+1, :) = vT;          % this trial, in deg or dB
                trB.(sigs{g}){si}(end+1, :) = vB;
            end
        end
        for g = 1:numel(sigs)
            if ~isempty(cT.(sigs{g}))
                mT = mean(cT.(sigs{g}), 1); mB = mean(cB.(sigs{g}), 1);
                if isPow(sigs{g}), mT = 10*log10(mT); mB = 10*log10(mB); end   % log of the mean, per condition
                accT.(sigs{g})(end+1, :) = mT;
                accB.(sigs{g})(end+1, :) = mB;
            end
        end
    end
    for g = 1:numel(sigs)
        if isempty(accT.(sigs{g})), continue, end          % no trial long enough
        Atop.(sigs{g})(si, :) = mean(accT.(sigs{g}), 1);
        Abot.(sigs{g})(si, :) = mean(accB.(sigs{g}), 1);
    end
end
say('Panel b, worst %d%% against best %d%% of cycles within trial\n', ...
    round(100*QUANT), round(100*QUANT));
for g = 1:numel(sigs)
    dA = Atop.(sigs{g}) - Abot.(sigs{g});
    Tb.(sigs{g}) = cluster_signflip(dA, N_PERM, ALPHA_CLUSTER, rs);
    say('  %-6s mean difference %+.3f (participants %+.3f to %+.3f); %s\n', sigs{g}, ...
        mean(dA(:)), min(mean(dA, 2)), max(mean(dA, 2)), cluster_text(Tb.(sigs{g}), x, []));
end
say('\n');

% ---- panels a and b: knee speed and EMG groups on the same cycles -----------
% Participant-mean waveforms, conditions weighted equally. EMG groups are
% normalised to the maximum of the participant's mean waveform, so the group
% curve shows the timing of the burst and not the amplitude of a few
% participants with large envelopes.
for s = {'ang', 'spd', 'emgExt', 'emgFlx'}
    W.(s{1}) = nan(nP, nT);
    for si = 1:nP
        perCond = cell2mat(arrayfun(@(c) mean(K(si).(s{1})(D(si).cond == c, :), 1, 'omitnan'), ...
            C.conditions(:), 'UniformOutput', false));
        W.(s{1})(si, :) = mean(perCond, 1, 'omitnan');
    end
    if startsWith(s{1}, 'emg')
        W.(s{1}) = W.(s{1}) ./ max(W.(s{1}), [], 2);
    end
end

% Harmonic content on a uniform circular grid (one point per percent): the
% amplitude of the first (F0, one peak per cycle) and second (2F0, two peaks)
% harmonic of each participant's mean waveform, the share A(2F0)/(A(F0)+A(2F0)),
% and the lag of the power behind the speed from the phase of the 2F0 component
% (2*pi of the 2F0 phase is 50 % of the cycle; positive = power later). The
% ms values use each participant's median cycle duration.
xu = 0:99;
U = struct();
for s = {'ang', 'spd', 'emgExt', 'emgFlx', 'err', 'theta', 'alpha'}
    U.(s{1}) = circ_resample(x, W.(s{1}), xu);
end
say('Panels a and b, harmonics of the participant-mean waveforms (group mean +/- s.e.m.)\n');
say('  %-7s %13s %13s %13s\n', 'signal', 'A(F0)', 'A(2F0)', 'A2F0/(A1+A2)');
H = struct();
for s = {'ang', 'spd', 'err', 'theta', 'alpha', 'emgExt', 'emgFlx'}
    [a1, a2, ph2] = harmonics(U.(s{1}));
    H.(s{1}) = struct('a1', a1, 'a2', a2, 'ph2', ph2, 'share', a2 ./ (a1 + a2));
    say('  %-7s %6.3f +/- %5.3f %6.3f +/- %5.3f %6.3f +/- %5.3f\n', s{1}, gmean(a1), sem(a1), ...
        gmean(a2), sem(a2), gmean(H.(s{1}).share), sem(H.(s{1}).share));
end
medDur = arrayfun(@(k) median(k.durationMs), K).';
say('Lag of power behind knee speed from the 2F0 phase (positive = power later)\n');
LagS = struct();
for b = {'theta', 'alpha'}
    dph = wrap_pi(H.(b{1}).ph2 - H.spd.ph2);
    lagPct = -dph / (2*pi) * 50;
    lagMs  = lagPct / 100 .* medDur;
    [~, pv] = ttest(lagPct);
    LagS.(b{1}) = lagPct;
    say('  %-6s %+5.1f +/- %4.1f %% of cycle (%+5.0f +/- %3.0f ms), t-test vs 0 p = %.3f (n = %d)\n', ...
        b{1}, mean(lagPct), sem(lagPct), mean(lagMs), sem(lagMs), pv, numel(lagPct));
end
say('Extrema of the group-mean waveforms (%% of cycle; reversals at 0 and %d)\n', TRANS_PCT);
for s = {'ang', 'spd', 'theta', 'alpha', 'emgExt', 'emgFlx'}
    m = mean(U.(s{1}), 1, 'omitnan');
    say('  %-7s maxima at %s, minima at %s\n', s{1}, mat2str(circ_extrema(m, 15)), mat2str(circ_extrema(-m, 15)));
end
% Burst peak of each muscle group against the nearest power peak, per
% participant (positive = power peak later than the burst).
say('Burst peak of each muscle group and the nearest power peak (participant means)\n');
BT = struct();
for g = {'emgExt', 'emgFlx'}
    for b = {'theta', 'alpha'}
        pkE = nan(nP, 1); dNear = nan(nP, 1);
        for si = 1:nP
            e = U.(g{1})(si, :); pw = U.(b{1})(si, :);
            if all(isnan(e)), continue, end
            [~, ie] = max(e); pkE(si) = xu(ie);
            pks = circ_extrema(pw, 15);
            if isempty(pks), continue, end
            dd = mod(pks - pkE(si) + 50, 100) - 50;
            [~, j] = min(abs(dd)); dNear(si) = dd(j);
        end
        [mE, sE] = circ_pct(pkE);
        [~, pv] = ttest(dNear(isfinite(dNear)));
        BT.(g{1}).(b{1}) = struct('pkE', pkE, 'dNear', dNear);
        say('  %-6s burst peak at %4.1f +/- %3.1f %%; nearest %-5s peak %+5.1f +/- %3.1f %% later (p = %.3f, n = %d)\n', ...
            g{1}, mE, sE, b{1}, gmean(dNear), sem(dNear), pv, sum(isfinite(dNear)));
    end
end
% Demand invariance of the modulation depth: per-cycle power in the fast
% phases (group-mean speed above half its maximum) minus the slow phases,
% averaged per participant and condition; paired t-tests against Low.
mS = mean(W.spd, 1); fast = mS > 0.5 * max(mS);
say('Modulation depth per condition, power(fast phases) - power(slow phases), fast = speed above half maximum\n');
for b = 1:numel(bandNames)
    band = bandNames{b};
    pc = nan(nP, nCond);
    for si = 1:nP
        dep = mean(D(si).(band)(:, fast), 2) - mean(D(si).(band)(:, ~fast), 2);
        for c = 1:nCond, pc(si, c) = mean(dep(D(si).cond == C.conditions(c))); end
    end
    [~, pHL] = ttest(pc(:, 3), pc(:, 1)); [~, pML] = ttest(pc(:, 2), pc(:, 1));
    say('  %-6s Low %.2f +/- %.2f, Medium %.2f +/- %.2f, High %.2f +/- %.2f dB; High-Low %+.2f (p = %.3f), Medium-Low %+.2f (p = %.3f)\n', ...
        band, mean(pc(:,1)), sem(pc(:,1)), mean(pc(:,2)), sem(pc(:,2)), mean(pc(:,3)), sem(pc(:,3)), ...
        mean(pc(:,3) - pc(:,1)), pHL, mean(pc(:,2) - pc(:,1)), pML);
end
say('\n');


%% ===========================================================================
%  Step 3. Supplementary maps, phase x lag correlation across cycles
%  ===========================================================================
fprintf('Step 3/4  Supplementary maps, correlation across cycles per phase and lag ...\n');
step  = x(2) - x(1);
lagsB = -round(MAX_LAG_PCT/step):round(MAX_LAG_PCT/step);
lagP  = lagsB * step;
for b = 1:numel(bandNames), Zc.(bandNames{b}) = nan(nP, nT, numel(lagsB)); end
for si = 1:nP
    d   = D(si);
    grp = findgroups(d.cond, d.trial);
    keep = ismember(grp, find(accumarray(grp, 1) >= 2));
    E = centre_by(d.err(keep, :), grp(keep));
    for b = 1:numel(bandNames)
        P  = centre_by(d.(bandNames{b})(keep, :), grp(keep));
        rm = rmap(E, P, lagsB);
        rc = rm; rc(rc > 0.999999) = 0.999999; rc(rc < -0.999999) = -0.999999;  % keeps NaN
        Zc.(bandNames{b})(si, :, :) = atanh(rc);
    end
end
say('Supplementary maps, r across cycles (within trial), error phase x lag of power (+ = power later)\n');
for b = 1:numel(bandNames)
    band = bandNames{b};
    Rc.(band) = tanh(squeeze(mean(Zc.(band), 1, 'omitnan')));
    fprintf('          %s cluster test ...\n', band);
    Tc.(band) = cluster_signflip(Zc.(band), N_PERM, ALPHA_CLUSTER, rs);
    say('  %-6s largest |group r| %.3f; %s\n', band, max(abs(Rc.(band)(:)), [], 'omitnan'), ...
        cluster_text(Tc.(band), x, lagP));
end
save(resFile, 'W', 'U', 'H', 'LagS', 'BT', 'Atop', 'Abot', 'Tb', 'Rc', 'Tc', ...
    'x', 'xu', 'lagP', 'xEdge', '-v7');

end   % ~PLOT_ONLY


%% ===========================================================================
%  Step 4. Figure 5 (panels a and b) and the supplementary maps
%  ===========================================================================
%  Style follows Figures 3 and 4 (ersp_params p.plot): Arial, 6 pt ticks,
%  7 pt labels, 5 pt event labels, 8 pt bold panel letters, 0.5 pt axes, box
%  on, the FlxE/ExtS event as a grey dashed line inside each axes and the
%  three event labels (FlxS, FlxE/ExtS, ExtE) rotated in a row above the top
%  axes of each column, ticks at the three events labelled 0, 50, 100.
%  Legends sit inside the axes (keyline + black text, no box); no coloured
%  text. Axis titles are placed by hand at the Figure 3/4 distance (see the
%  layout block and place_label), not by xlabel/ylabel.
fprintf('Step 4/4  Drawing ...\n');
ST = figure_style(p);
colE = [0.25 0.25 0.25]; colT = [0.29 0.25 0.63]; colA = [0.07 0.53 0.06];
% Worst and best cycles: magenta and cyan (Tol's palette, #AA3377 and #33BBEE),
% chosen to stay clear of the pressure colours (cfg.colors P1 blue, P3 orange,
% P6 plum) and the band colours (theta purple, alpha green). They also differ in
% lightness, so the pair survives greyscale printing.
colWorst = [170 51 119]/255; colBest = [51 187 238]/255;
evX = [0, xEdge, 100];

% ---- layout in mm ----------------------------------------------------------
%  Two rows. Top row: a (knee speed and power) and b (EMG groups and power),
%  each one axes with two y axes. Bottom row: c, three equal axes side by
%  side, tracking error, theta power and alpha power; theta and alpha share
%  one y range and one y title (on theta), the band named inside each axes.
%  Axis titles are placed by hand as in Figures 3 and 4 (plot_cluster_pair_figure):
%  a tick-label row (5 mm for y, 3 mm for x), the gap p.plot.yLabelGapMM or
%  xLabelGapMM, then a 4 mm title row. An axis with a title therefore takes
%  9.5 mm, tick labels alone 5 mm, and every title sits at the same distance
%  from its axis.
L.W = 180; L.H = 140;
L.yTick = 5; L.xTick = 3; L.labRow = 4;
L.yGap  = p.plot.yLabelGapMM; L.xGap = p.plot.xLabelGapMM;
L.yl  = L.yTick + L.yGap + L.labRow;   % a y axis with tick labels and title (9.5)
L.yr  = L.yl;                          % the same on the right
L.yt  = L.yTick;                       % tick labels only (5)
L.xb  = L.xTick + L.xGap + L.labRow;   % below an axes with an x title (7.5)
L.bottom = L.xb + 0.5;         % the x title of the bottom row ends 0.5 mm above the page edge
L.axH    = 50;                 % height of every axes
L.evRow  = 6;                  % event label row above each axes
L.legRow = 0;                  % legends sit inside the axes
L.rowGap = L.xb + 4;           % x title of row 1 plus 4 mm of air above the event labels of row 2
L.gap    = 6;                  % white space between neighbouring axes blocks
L.right  = 3;                  % margin right of the right-most title (3, not 2: the last x tick label overhangs the axes, and the export must stay within 180 mm)
L.letter = 3.5;                % column at the left page edge for the panel letters, left of the y titles
topY   = L.bottom + L.axH + L.evRow + L.rowGap;   % bottom of the top-row axes
rightEdge = L.W - L.right;
% Bottom row: error | theta (with its y title) | alpha (tick labels only),
% three equal axes filling the width. Top row: two equal dual-axis panels
% whose right y title ends at the same right edge. All widths follow from
% the title spec above, so nothing has to be measured after drawing.
cpW    = (rightEdge - L.letter - L.yl - L.gap - L.yl - L.gap - L.yt) / 3;  ceW = cpW;
ceLeft = L.letter + L.yl;
cpLeft = [ceLeft + ceW + L.gap + L.yl, ceLeft + ceW + L.gap + L.yl + cpW + L.gap + L.yt];
aW = (rightEdge - L.letter - 2*L.yl - 2*L.yr - L.gap) / 2; bW = aW;
aLeft = L.letter + L.yl;
bLeft = aLeft + aW + L.yr + L.gap + L.yl;
letterX = 0;                   % panel letters at the left page edge, left of the y titles
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 L.W/10 L.H/10], ...
    'Renderer', p.plot.renderer);
legYtop = topY + L.axH + L.evRow;
legY    = L.bottom + L.axH + L.evRow;

% ---- a, knee speed and power ------------------------------------------------
ax = mm_axes(fig, L, aLeft, topY, aW, L.axH);
yyaxis(ax, 'left');
hS = band_line(ax, x, W.spd, colE, 1.5);
place_label(ax, L, ST, 'y', ['Knee speed (' char(176) ' s^{-1})']);
ylim(ax, [0, 1.55 * max(mean(W.spd, 1))]);                 % headroom for the legend
yyaxis(ax, 'right');
hT = band_line(ax, x, W.theta, colT, 1.5);
hA = band_line(ax, x, W.alpha, colA, 1.5);
place_label(ax, L, ST, 'yr', 'Power (dB)');
aPowLim = [-1.6 1.6]; powTicks = -1.5:0.5:1.5;             % one power range and tick set for every power axis
ylim(ax, aPowLim); set(ax, 'YTick', powTicks);
ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
style_cycle_axes(ax, evX, ST, true);
place_label(ax, L, ST, 'x', p.plot.xLabel);
draw_event_labels(ax, evX, ST, L.evRow, L.axH);
inside_legend(ax, [hS hT hA], {'Knee speed', 'Theta power', 'Alpha power'}, ST);
mm_letter(fig, L, letterX, legYtop + L.legRow, 'a', ST);

% ---- b, EMG groups and power -------------------------------------------------
ax = mm_axes(fig, L, bLeft, topY, bW, L.axH);
yyaxis(ax, 'left');
hX = band_line(ax, x, W.emgExt, colE, 1.5);
hF = band_line(ax, x, W.emgFlx, colE, 1.5); hF.LineStyle = '--';
place_label(ax, L, ST, 'y', 'EMG envelope (fraction of max.)');
ylim(ax, [0 1.3]);                                         % headroom for the four-line legend
set(ax, 'YTick', 0:0.5:1);
yyaxis(ax, 'right');
hT = band_line(ax, x, W.theta, colT, 1.5);
hA = band_line(ax, x, W.alpha, colA, 1.5);
place_label(ax, L, ST, 'yr', 'Power (dB)');
ylim(ax, aPowLim); set(ax, 'YTick', powTicks);             % same power range as panel a
ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
style_cycle_axes(ax, evX, ST, true);
place_label(ax, L, ST, 'x', p.plot.xLabel);
draw_event_labels(ax, evX, ST, L.evRow, L.axH);
inside_legend(ax, [hX hF hT hA], {'Knee extensors', 'Knee flexors', 'Theta power', 'Alpha power'}, ST);
mm_letter(fig, L, bLeft - L.yl - L.letter + letterX, legYtop + L.legRow, 'b', ST);   % same offset from its y title as a and c

% ---- c, tracking error -------------------------------------------------------
ax = mm_axes(fig, L, ceLeft, L.bottom, ceW, L.axH);
hb = b_panel(ax, x, Abot.err, Atop.err, Tb.err.sig, colBest, colWorst);
yl = ylim(ax); ylim(ax, [yl(1) ERR_YMAX]);                  % fixed top, cluster strip kept
place_label(ax, L, ST, 'y', ['Tracking error (' char(176) ')']);
inside_legend(ax, hb([2 1]), {'Worst 25%', 'Best 25%'}, ST);
style_cycle_axes(ax, evX, ST, true);
place_label(ax, L, ST, 'x', p.plot.xLabel);
draw_event_labels(ax, evX, ST, L.evRow, L.axH);

% ---- c, theta and alpha, next to each other ------------------------------------
pw = {'theta', 'alpha'}; pName = {'Theta', 'Alpha'};
% theta and alpha on one y range, so their sizes compare directly
yr = [inf -inf];
for k = 1:2
    for M = {Abot.(pw{k}), Atop.(pw{k})}
        m = mean(M{1}, 1, 'omitnan'); se = std(M{1}, 0, 1, 'omitnan') / sqrt(size(M{1}, 1));
        yr = [min(yr(1), min(m - se)), max(yr(2), max(m + se))];
    end
end
yr = yr + [-0.05 0.05] * diff(yr);
yr = aPowLim;                                              % same power range as panel a
for k = 1:2
    ax = mm_axes(fig, L, cpLeft(k), L.bottom, cpW, L.axH);
    b_panel(ax, x, Abot.(pw{k}), Atop.(pw{k}), Tb.(pw{k}).sig, colBest, colWorst, yr, true);
    set(ax, 'YTick', powTicks);
    style_cycle_axes(ax, evX, ST, true);
    place_label(ax, L, ST, 'x', p.plot.xLabel);
    draw_event_labels(ax, evX, ST, L.evRow, L.axH);
    text(ax, 0.06, 0.96, pName{k}, 'Units', 'normalized', 'FontName', ST.font, ...
        'FontSize', ST.fontSize, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    if ~any(Tb.(pw{k}).sig)                       % where the cluster bar would sit
        text(ax, 0.5, 0.04, 'No significant cluster', 'Units', 'normalized', ...
            'FontName', ST.font, 'FontSize', ST.tick, 'FontAngle', 'italic', ...
            'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
    if k == 1, place_label(ax, L, ST, 'y', 'Power (dB)'); end   % alpha keeps its tick labels, shares the title
end
mm_letter(fig, L, letterX, legY + L.legRow, 'c', ST);

save_all(fig, figDir, 'figure5_parieto_occipital', {'pdf', 'png', 'eps', 'svg'});

if ~PLOT_ONLY

% ---- supplementary: phase x lag maps, theta and alpha ------------------------
LS.W = 180; LS.H = 78; LS.bottom = 12; LS.axH = 52; mapW = 62;
figS = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 LS.W/10 LS.H/10], ...
    'Renderer', p.plot.renderer);
lims = max(abs([Rc.theta(:); Rc.alpha(:)]), [], 'omitnan') * [-1 1];
lefts = [18 100];
for b = 1:numel(bandNames)
    band = bandNames{b};
    ax = mm_axes(figS, LS, lefts(b), LS.bottom, mapW, LS.axH);
    draw_map(ax, x, lagP, Rc.(band), Tc.(band), step, lims, ST);
    style_cycle_axes(ax, evX, ST, true);
    set(ax, 'YTick', -25:25:25);
    xlabel(ax, 'Phase of the error (%)');
    ylabel(ax, sprintf('Lag of %s power (%% of cycle)', band));
    draw_event_labels(ax, evX, ST, 6, LS.axH);
    mm_letter(figS, LS, lefts(b) - 15, LS.bottom + LS.axH + 6, char('a' + b - 1), ST);
    if b == numel(bandNames)
        cb = colorbar(ax, 'Units', 'centimeters');
        cb.Position = [(lefts(b) + mapW + 3)/10, LS.bottom/10, 0.25, LS.axH/10];
        cb.Label.String = 'r across cycles'; cb.FontSize = ST.tick; cb.FontName = ST.font;
        cb.Label.FontSize = ST.label; cb.LineWidth = ST.axLW;
        ax.Position = [lefts(b)/10, LS.bottom/10, mapW/10, LS.axH/10];
    end
end
save_all(figS, figDir, 'figureS_figure5_phase_lag_maps', {'pdf', 'png'});

% ---- QC: panel b for every participant, one figure per signal ---------------------
%  Line = that participant's curve as used in the group panel (log of the mean
%  for power). Shading = SD across trials of the per-trial curves, which is the
%  spread a single trial's worst or best cycles show, not the precision of the
%  mean. Each tile has its own y range.
qcDir = fullfile(figDir, 'qc');
if exist(qcDir, 'dir') ~= 7, mkdir(qcDir); end
qcName = struct('err', 'tracking error (deg)', 'theta', 'theta power (dB)', 'alpha', 'alpha power (dB)');
for g = 1:numel(sigs)
    sg = sigs{g};
    nCol = 4; nRow = ceil(nP / nCol);
    figQ = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 36 7*nRow]);
    tl = tiledlayout(figQ, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
    for si = 1:nP
        ax = nexttile(tl); hold(ax, 'on');
        if isempty(trT.(sg){si})
            title(ax, sprintf('S%d, no trial with %d cycles', D(si).subject, MIN_CYCLES), 'FontSize', 8);
            continue
        end
        sdT = std(trT.(sg){si}, 0, 1); sdB = std(trB.(sg){si}, 0, 1);
        sd_band(ax, x, Abot.(sg)(si, :), sdB, colBest);
        sd_band(ax, x, Atop.(sg)(si, :), sdT, colWorst);
        xline(ax, xEdge, '--', 'Color', ST.evColor, 'LineWidth', ST.evLW, 'Tag', 'nc_frame');
        dlt = mean(Atop.(sg)(si, :) - Abot.(sg)(si, :));
        title(ax, sprintf('S%d (%d trials)  worst - best %+.2f', D(si).subject, ...
            size(trT.(sg){si}, 1), dlt), 'FontSize', 8, 'FontWeight', 'normal');
        set(ax, 'XLim', [0 100], 'XTick', evX, 'XTickLabel', ST.cycleTicks, 'FontSize', 7, 'Box', 'on');
    end
    xlabel(tl, 'Cycle (%)'); ylabel(tl, qcName.(sg));
    title(tl, sprintf(['%s: worst (magenta) and best (cyan) 25%% of cycles within trial, per participant. ' ...
        'Shading: SD across trials'], qcName.(sg)), 'FontSize', 10);
    save_all(figQ, qcDir, ['figure5b_per_participant_' sg], {'pdf', 'png'});
end
end   % ~PLOT_ONLY
fprintf('Written to %s\n', figDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================
function [D, axisInfo] = build_cycle_data(C, p, BANDS, APPLY_QC, SKIP)
%BUILD_CYCLE_DATA  Cycle-level error and band power, Fig. 3/4 power pipeline.
in = ensure_coupling_inputs(C, 'needPower', false, 'rebuildPairing', false, 'rebuildError', false);
loaded = load(C.clusterICFile, 'SUBJECTS_ICS');
entry  = loaded.SUBJECTS_ICS{strcmp(loaded.SUBJECTS_ICS(:, 1), C.cluster), 2};
subj   = C.subjects(entry.Subjects(:));  ics = double(entry.ICs(:));
[subj, o] = sort(subj);  ics = ics(o);
bandNames = fieldnames(BANDS);  nCond = numel(C.conditions);
Dc = cell(1, numel(subj));
for si = 1:numel(subj)
    sub = subj(si);  compVar = sprintf('comp%d', ics(si));
    fprintf('          S%d, %s ... ', sub, compVar);
    tf = load(fullfile(C.paths.icatimef, sprintf('S%d.icatimef', sub)), '-mat', ...
        compVar, 'times', 'freqs', 'trialinfo', 'parameters');
    pw = real(tf.(compVar) .* conj(tf.(compVar)));
    tw = tf.parameters{find(strcmp(tf.parameters, 'timewarpms'), 1) + 1};
    times = double(tf.times(:)).';  keepT = times < tw(end);
    pw  = pw(:, keepT, :);
    pct = 100 * (times(keepT) - tw(1)) / (tw(end) - tw(1));
    freqs  = double(tf.freqs(:)).';
    conds  = cellfun(@to_num, {tf.trialinfo.cond}).';
    trials = cellfun(@to_num, {tf.trialinfo.trial}).';
    good = ~APPLY_QC & true(size(conds));
    for c = 1:nCond * APPLY_QC
        idx = find(conds == C.conditions(c));
        [~, isBad] = flag_bad_trials(squeeze(num2cell(pw(:, :, idx), [1 2])), freqs, trials(idx), ...
            'HighBand', p.qc.highBand, 'RefBand', p.qc.refBand, 'HotZ', p.qc.hotZ, ...
            'Zth', p.qc.zThreshold, 'CorrType', p.qc.corrType);
        good(idx(~isBad)) = true;
    end
    meanTF = arrayfun(@(c) mean(pw(:, :, good & conds == c), 3), C.conditions, 'UniformOutput', false);
    baseline = mean(mean(cat(3, meanTF{:}), 3), 2);
    iPair = find([in.pairing.subject] == sub, 1);  iTrk = find([in.trk.subject] == sub, 1);
    errCycle = nan(size(pw, 3), numel(in.axis.pct));  cycNum = nan(size(pw, 3), 1);
    [isKept, pos] = ismember((1:size(pw, 3)).', in.pairing(iPair).keepTF);
    [found, rowTrk] = ismember(in.pairing(iPair).pairs, in.trk(iTrk).trialEpoch, 'rows');
    for k = find(isKept).'
        j = pos(k);
        if found(j)
            errCycle(k, :) = in.trk(iTrk).error(rowTrk(j), :);
            cycNum(k) = in.pairing(iPair).pairs(j, 2);
        end
    end
    if numel(in.axis.pct) ~= numel(pct) || max(abs(in.axis.pct(:).' - pct)) > 1e-6
        errCycle = interp1(in.axis.pct(:), errCycle.', pct(:), 'linear', NaN).';
    end
    use = good & all(isfinite(errCycle), 2) & cycNum > SKIP;
    S = struct('subject', sub, 'cond', conds(use), 'trial', trials(use), 'err', errCycle(use, :));
    for b = 1:numel(bandNames)
        fIdx = freqs >= BANDS.(bandNames{b})(1) & freqs < BANDS.(bandNames{b})(2);
        cyc  = 10*log10(pw(fIdx, :, use) ./ baseline(fIdx));
        S.(bandNames{b}) = reshape(mean(cyc, 1), size(cyc, 2), []).';           % per-cycle dB
        % Linear power relative to the baseline, band-averaged, per cycle. Means
        % over cycles are taken on THIS and converted to dB afterwards (log of
        % the mean), as Figures 3 and 4 do. Averaging per-cycle dB instead (mean
        % of the log) sits about 2.5 dB lower, because single-cycle power is
        % roughly exponentially distributed (see the note at panel a).
        rat = pw(fIdx, :, use) ./ baseline(fIdx);
        S.([bandNames{b} '_lin']) = reshape(mean(rat, 1), size(rat, 2), []).';
    end
    Dc{si} = S;
    fprintf('%d cycles\n', sum(use));
end
D = [Dc{:}];
axisInfo = struct('pct', pct, 'warpFrac', in.axis.warpFrac);
end

function rm = rmap(E, P, lagsB)
nB = size(E, 2); rm = nan(nB, numel(lagsB));
Ec = E - mean(E, 1); Pc = P - mean(P, 1);
nE = sqrt(sum(Ec.^2, 1)); nPw = sqrt(sum(Pc.^2, 1));
for iL = 1:numel(lagsB)
    ip = max(1, 1 - lagsB(iL)):min(nB, nB - lagsB(iL));
    jp = ip + lagsB(iL);
    rm(ip, iL) = (sum(Ec(:, ip) .* Pc(:, jp), 1) ./ (nE(ip) .* nPw(jp))).';
end
end

function M = centre_by(M, grp)
for g = unique(grp).'
    k = grp == g;  M(k, :) = M(k, :) - mean(M(k, :), 1);
end
end

function S = cluster_signflip(Zin, nPerm, alpha, rs)
sz = size(Zin); n0 = sz(1); dims = sz(2:end);
if numel(dims) == 1, dims = [1 dims]; end
Zr = reshape(Zin, n0, []);
Zr = Zr(any(isfinite(Zr), 2), :); n = size(Zr, 1);
S = struct('n', n, 'clusters', struct('idx', {}, 'mass', {}, 'p', {}), 'sig', false(dims), 'minP', NaN);
thr = tinv(1 - alpha/2, n - 1);
cl  = find_clusters(reshape(tmap(Zr), dims), thr);
nullMax = zeros(nPerm, 1);
for i = 1:nPerm
    cp = find_clusters(reshape(tmap(Zr .* sign(rand(rs, n, 1) - 0.5)), dims), thr);
    if ~isempty(cp), nullMax(i) = max(abs([cp.mass])); end
end
for k = 1:numel(cl)
    cl(k).p = (1 + sum(nullMax >= abs(cl(k).mass))) / (nPerm + 1);
    if cl(k).p < 0.05, S.sig(cl(k).idx) = true; end
end
S.clusters = cl;
if ~isempty(cl), S.minP = min([cl.p]); end
end

function t = tmap(Zr)
nOk = sum(isfinite(Zr), 1);
t = mean(Zr, 1, 'omitnan') ./ (std(Zr, 0, 1, 'omitnan') ./ sqrt(nOk));
t(nOk < 3) = NaN;
end

function cl = find_clusters(t, thr)
cl = struct('idx', {}, 'mass', {}, 'p', {});
for sgn = [1 -1]
    mask = sgn * t > thr;
    if ~any(mask(:)), continue, end
    if exist('bwconncomp', 'file') == 2
        cc = bwconncomp(mask, 4); comps = cc.PixelIdxList;
    else
        lab = label4(mask); comps = arrayfun(@(k) find(lab == k), 1:max(lab(:)), 'UniformOutput', false);
    end
    for k = 1:numel(comps)
        idx = comps{k};
        cl(end+1) = struct('idx', idx(:).', 'mass', sum(t(idx)), 'p', NaN); %#ok<AGROW>
    end
end
end

function L = label4(mask)
L = zeros(size(mask)); id = 0; [nr, nc] = size(mask);
for start = find(mask(:)).'
    if L(start), continue, end
    id = id + 1; stack = start; L(start) = id;
    while ~isempty(stack)
        q = stack(end); stack(end) = [];
        [i, j] = ind2sub([nr nc], q);
        nb = [i-1 j; i+1 j; i j-1; i j+1];
        nb = nb(nb(:,1) >= 1 & nb(:,1) <= nr & nb(:,2) >= 1 & nb(:,2) <= nc, :);
        for k = 1:size(nb, 1)
            qq = sub2ind([nr nc], nb(k,1), nb(k,2));
            if mask(qq) && ~L(qq), L(qq) = id; stack(end+1) = qq; end %#ok<AGROW>
        end
    end
end
end

function s = cluster_text(S, ax1, ax2)
if isempty(S.clusters), s = sprintf('no cluster above threshold (n = %d)', S.n); return, end
[~, o] = sort([S.clusters.p]);
parts = {};
for k = o(1:min(3, numel(o)))
    c = S.clusters(k);
    if isempty(ax2)
        parts{end+1} = sprintf('%.0f-%.0f%%, mass %+.1f, p = %.4f', ax1(min(c.idx)), ax1(max(c.idx)), c.mass, c.p); %#ok<AGROW>
    else
        [ip, il] = ind2sub(size(S.sig), c.idx);
        parts{end+1} = sprintf('phase %.0f-%.0f%%, lag %+.0f to %+.0f%%, mass %+.1f, p = %.4f', ...
            ax1(min(ip)), ax1(max(ip)), ax2(min(il)), ax2(max(il)), c.mass, c.p); %#ok<AGROW>
    end
end
s = sprintf('smallest cluster p = %.4f; strongest: %s (n = %d)', S.minP, strjoin(parts, '; '), S.n);
end

function draw_map(ax, x, lagP, R, T, step, lims, ST)
%DRAW_MAP  Group r map in the ERSP colormap; lags outside the cycle drawn as 0.
%   ersp_colormap puts its pale midpoint slightly below the centre of the
%   map (see its header), so white sits marginally below r = 0.
M = R.'; Mshow = M; Mshow(isnan(Mshow)) = 0;
imagesc(ax, x, lagP, Mshow, lims);
colormap(ax, ersp_colormap());
if any(T.sig(:))
    contour(ax, x, lagP, double(T.sig.'), [0.5 0.5], 'LineColor', ST.maskColor, ...
        'LineWidth', ST.maskLW);
end
yline(ax, 0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', ST.axLW);
axis(ax, 'xy'); ylim(ax, lagP([1 end]) + [-1 1]*step/2);
end

function h = band_line(ax, x, M, col, lw)
% Group mean +/- s.e.m. Curves are drawn at 1.5 pt, as the condition curves
% in Figures 2 to 4 (author decision, 13 Nov 2026).
ok = all(isfinite(M), 2);
m = mean(M(ok, :), 1); se = std(M(ok, :), 0, 1) / sqrt(sum(ok));
fill(ax, [x, fliplr(x)], [m - se, fliplr(m + se)], col, 'FaceAlpha', 0.2, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
h = plot(ax, x, m, '-', 'Color', col, 'LineWidth', lw);
end

function mark_sig(ax, x, sig)
if ~any(sig), return, end
yl = ylim(ax); y = yl(1) + 0.04 * diff(yl);
d = diff([0 sig(:).' 0]); st = find(d == 1); en = find(d == -1) - 1;
for k = 1:numel(st)
    plot(ax, x([st(k) en(k)]), [y y], '-k', 'LineWidth', 1.8, 'HandleVisibility', 'off');
end
end

function ST = figure_style(p)
%FIGURE_STYLE  The Figure 3/4 typography and line weights from ersp_params.
ST.font   = p.plot.fontName;          ST.tick  = p.plot.tickFontSize;
ST.label  = p.plot.labelFontSize;     ST.event = p.plot.eventFontSize;
ST.letter = p.plot.panelLabelFontSize; ST.letterWeight = p.plot.panelLabelFontWeight;
ST.axLW   = p.plot.axisLineWidth;     ST.evColor = p.plot.eventLineColor;
ST.evLW   = p.plot.eventLineWidth;    ST.evLabels = p.plot.eventLabels;
ST.evInsetMM = p.plot.eventLabelInsetMM;   % fixed mm from the axes edge, as in Figures 2 to 4
ST.cycleTicks = p.plot.cycleTicks;    ST.maskColor = p.plot.maskColor;
ST.maskLW = p.plot.maskLineWidth;     ST.fontSize = p.plot.fontSize;
end

function place_label(ax, L, ST, side, str)
%PLACE_LABEL  Axis title at a fixed distance from the axes, as Figures 3 and
%   4 do it (plot_cluster_pair_figure): beyond the tick-label row and the
%   gap of ersp_params, centred in the title row. SIDE is 'x' (below), 'y'
%   (left) or 'yr' (right). Positions are in axes-normalised units, so they
%   depend on the axes size in mm, read from its Position.
pos = ax.Position; wMM = pos(3) * L.W; hMM = pos(4) * L.H;
yOff = (L.yTick + L.yGap + L.labRow/2) / wMM;
xOff = (L.xTick + L.xGap + L.labRow/2) / hMM;
switch side
    case 'x',  xy = [0.5, -xOff];   rot = 0;
    case 'y',  xy = [-yOff, 0.5];   rot = 90;
    case 'yr', xy = [1 + yOff, 0.5]; rot = 90;
end
text(ax, xy(1), xy(2), str, 'Units', 'normalized', 'Rotation', rot, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontName', ST.font, 'FontSize', ST.label, 'Color', 'k', 'Clipping', 'off');
end

function ax = mm_axes(fig, L, left, bottom, w, h)
ax = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', [left/L.W, bottom/L.H, w/L.W, h/L.H]);
hold(ax, 'on');
end

function style_cycle_axes(ax, evX, ST, showTickLabels)
%STYLE_CYCLE_AXES  Figure 3/4 axes: box on, ticks at the events, mid-event line.
xline(ax, evX(2), '--', 'Color', ST.evColor, 'LineWidth', ST.evLW, 'HandleVisibility', 'off', 'Tag', 'nc_frame');
set(ax, 'XLim', [evX(1) evX(end)], 'XTick', evX, 'FontName', ST.font, ...
    'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'Layer', 'top', ...
    'TickDir', 'in');
if showTickLabels, set(ax, 'XTickLabel', ST.cycleTicks); else, set(ax, 'XTickLabel', []); end
ax.XLabel.FontSize = ST.label; ax.YLabel.FontSize = ST.label;
if numel(ax.YAxis) > 1, ax.YAxis(2).Label.FontSize = ST.label; end
end

function draw_event_labels(ax, evX, ST, rowMM, axHmm)
%DRAW_EVENT_LABELS  FlxS, FlxE/ExtS, ExtE rotated in a row above the axes,
%   the outer two inset from the axes edges as in plot_cluster_pair_figure.
yNorm = 1 + (rowMM/2) / axHmm;
for i = 1:numel(evX)
    xn = (evX(i) - evX(1)) / (evX(end) - evX(1));
    inset = mm_to_axes_width(ax, ST.evInsetMM);
    if i == 1, xn = xn + inset; elseif i == numel(evX), xn = xn - inset; end
    [xD, yD] = norm_to_data(ax, xn, yNorm);
    text(ax, xD, yD, ST.evLabels{i}, 'Rotation', 90, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontName', ST.font, 'FontSize', ST.event, 'Clipping', 'off');
end
end

function legend_row(fig, L, left, bottom, cols, names, ST)
%LEGEND_ROW  One row of keylines with black text. Each entry is as wide as its
%   text (about 0.5 x font size in mm per character), so no label wraps.
keyMM = 5; gapMM = 4; x0 = left;
for k = 1:numel(names)
    txtMM = 0.55 * ST.fontSize * 0.3528 * numel(names{k});      % ~1.36 mm per char at 7 pt (Arial ~0.5 em)
    annotation(fig, 'line', [x0, x0 + keyMM]/L.W, [bottom + 2, bottom + 2]/L.H, ...
        'Color', cols{k}, 'LineWidth', 1.5);   % keylines match the 1.5 pt curves
    annotation(fig, 'textbox', [(x0 + keyMM + 1)/L.W, bottom/L.H, (txtMM + 2)/L.W, 4/L.H], ...
        'String', names{k}, 'EdgeColor', 'none', 'FontName', ST.font, 'FontSize', ST.fontSize, ...
        'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left', 'Margin', 0, ...
        'FitBoxToText', 'off');
    x0 = x0 + keyMM + 1 + txtMM + gapMM;
end
end

function sd_band(ax, x, m, sd, col)
fill(ax, [x, fliplr(x)], [m - sd, fliplr(m + sd)], col, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot(ax, x, m, '-', 'Color', col, 'LineWidth', 1.2);
end

function h = b_panel(ax, x, best, worst, sig, colBest, colWorst, yl, exact)
%B_PANEL  Best and worst quarter, mean +/- s.e.m.; cluster bar in a strip below.
%   YL, if given, fixes the data range (before the strip is added).
h = [band_line(ax, x, best, colBest, 1.5), band_line(ax, x, worst, colWorst, 1.5)];
if nargin < 8 || isempty(yl), yl = ylim(ax); end
if nargin < 9, exact = false; end
if exact, ylim(ax, yl); else, ylim(ax, [yl(1) - 0.12*diff(yl), yl(2)]); end   % exact: no extra strip
mark_sig(ax, x, sig);
end

function inside_legend(ax, h, names, ST, loc)
%INSIDE_LEGEND  Compact legend inside the axes, no box, black text. LOC is the
%   legend location ('northwest' by default; 'north' sits over the reversal,
%   where every cycle-locked curve is at its minimum).
if nargin < 5, loc = 'northwest'; end
lg = legend(ax, h, names, 'Location', loc, 'Box', 'off', 'FontName', ST.font, ...
    'FontSize', ST.tick, 'AutoUpdate', 'off');
lg.ItemTokenSize = [14 6];   % keyline long enough to show a dash pattern
end

function S = subset_rows(S, keep)
%SUBSET_ROWS  Keep the rows KEEP of every per-cycle field of the struct S
%   (fields whose first dimension equals numel(keep)); other fields untouched.
n = numel(keep);
for f = fieldnames(S).'
    v = S.(f{1});
    if (isnumeric(v) || islogical(v)) && ndims(v) <= 3 && size(v, 1) == n && n > 1
        S.(f{1}) = v(keep, :, :);
    end
end
end

function U = circ_resample(x, W, xu)
%CIRC_RESAMPLE  Rows of W on the x axis (0..100) onto the uniform circular
%   grid xu, interpolating across the wrap.
U = nan(size(W, 1), numel(xu));
for i = 1:size(W, 1)
    w = W(i, :);
    xx = [x - 100, x, x + 100]; ww = [w, w, w];
    [xx, iu] = unique(round(xx, 6)); ww = ww(iu);
    U(i, :) = interp1(xx, ww, xu, 'linear');
end
end

function [a1, a2, ph2] = harmonics(U)
%HARMONICS  Amplitude of the first and second harmonic of each row (one row
%   is one period) and the phase of the second harmonic, from
%   c_k = (2/N) sum u(n) exp(-i 2 pi k n / N). A positive phase difference
%   means the signal is EARLIER, so lag (in samples) = -dphase/(2 pi k) N.
N = size(U, 2); n = 0:N-1;
c1 = (2/N) * (U * exp(-1i * 2*pi * 1 * n / N).');
c2 = (2/N) * (U * exp(-1i * 2*pi * 2 * n / N).');
a1 = abs(c1); a2 = abs(c2); ph2 = angle(c2);
end

function idx = circ_extrema(m, minDist)
%CIRC_EXTREMA  Zero-based positions of the local maxima of a periodic row that
%   are the largest within +/- minDist samples.
N = numel(m); idx = [];
for i = 1:N
    nb = mod((i-1) + (-minDist:minDist), N) + 1;
    if m(i) >= max(m(nb)) && m(i) > min(m(nb)), idx(end+1) = i - 1; end %#ok<AGROW>
end
end

function m = gmean(v)
m = mean(v(isfinite(v)));
end

function s = sem(v)
v = v(isfinite(v)); s = std(v) / sqrt(numel(v));
end

function y = wrap_pi(y)
y = mod(y + pi, 2*pi) - pi;
end

function [m, s] = circ_pct(pk)
%CIRC_PCT  Circular mean and s.e.m. of positions given in % of the cycle.
ph = pk(isfinite(pk)) / 100 * 2*pi;
mu = angle(mean(exp(1i * ph)));
m = mod(mu, 2*pi) / (2*pi) * 100;
d = wrap_pi(ph - mu);
s = std(d) / sqrt(numel(d)) / (2*pi) * 100;
end

function mm_letter(fig, L, left, bottom, letter, ST)
annotation(fig, 'textbox', [left/L.W, bottom/L.H, 5/L.W, 5/L.H], 'String', letter, ...
    'FontName', ST.font, 'FontSize', ST.letter, 'FontWeight', ST.letterWeight, ...
    'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'bottom');
end

function save_all(fig, outDir, name, formats)
apply_nc_figure_style(fig);   % NC minimums: Arial, text >= 5 pt, lines >= 1 pt
for f = formats
    switch f{1}
        case 'png', exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 600);
        case 'pdf', exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
        case 'eps', exportgraphics(fig, fullfile(outDir, [name '.eps']), 'ContentType', 'vector');
        case 'svg', print(fig, fullfile(outDir, [name '.svg']), '-dsvg');
    end
end
fprintf('          %s\n', name);
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end

function v = to_num(x)
if isnumeric(x), v = double(x); else, v = str2double(x); end
end

function emit(fids, varargin)
for f = fids
    if f > 0, fprintf(f, varargin{:}); end
end
end

function f = mm_to_axes_width(ax, mm)
% A horizontal distance in mm as a fraction of AX's width.
u = ax.Units; ax.Units = 'centimeters'; w = ax.Position(3) * 10; ax.Units = u;
f = mm / w;
end

function [x, y] = norm_to_data(ax, xn, yn)
% Normalized axes position to data units. Rotated text placed in normalized
% (or centimetre) units exports about 0.12 mm right of the same text placed
% in data units (MATLAB R2025b and R2026b, measured 14 Nov 2026), so the event
% labels are positioned in data units, as in Figure 2.
x = lim_at(xlim(ax), xn, ax.XScale, ax.XDir);
y = lim_at(ylim(ax), yn, ax.YScale, ax.YDir);
end

function v = lim_at(l, f, scale, dir)
if strcmp(dir, 'reverse'), f = 1 - f; end
if strcmp(scale, 'log'), v = 10.^(log10(l(1)) + f * diff(log10(l)));
else, v = l(1) + f * diff(l); end
end
