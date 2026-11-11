%FIGURE5_PHASE_CROSSCORR  Is PO power linked to tracking error, phase by phase?
%
%   The question. Parieto-occipital (PO) power and tracking error both rise and
%   fall with the movement cycle. Are they linked, or do both only follow the
%   cycle? The average curves cannot tell: they look alike in both cases. What
%   differs is this. At a FIXED phase the error still varies from cycle to
%   cycle (some cycles go worse than others).
%       linked      ->  at that phase, cycles with more error have different power
%       cycle only  ->  at that phase, power is the same whatever the error
%
%   The analysis. Every sample of the cycle is a phase (BIN_PCT = 0), or the
%   cycle is cut into phase bins BIN_PCT wide. For every
%   phase bin phi of the ERROR and every lag L, the error in bin phi is
%   correlated, ACROSS CYCLES, with the power in bin phi + L:
%
%       r(phi, L) = corr over cycles of  error(phi)  and  power(phi + L)
%
%   L = 0 asks whether error and power go together at the same phase. L > 0
%   asks whether power LATER in the cycle follows the error (power after
%   error); L < 0 the reverse. This is the cross-correlation of Fig. 5b, but
%   computed across cycles at fixed phases instead of along time within a
%   trial, so the shared cycle shape cannot create a correlation: every r uses
%   one phase of the error and one phase of the power, never a comparison of
%   different phases within one cycle. Lags stay inside the cycle (cycles are
%   separate epochs), so the map has empty corners.
%
%   Three summaries per band:
%     a  r at lag 0 as a function of phase
%     b  the full map, error phase x lag
%     c  r averaged over phases as a function of lag (the analogue of Fig. 5b)
%
%   Data. Power as in Figs 3 and 4 (cycle QC, shared per-frequency baseline,
%   dB, band average), tracking error (deg) from the same cycles through the
%   epoch pairing map. The first SKIP_FIRST_CYCLES cycles of each trial are
%   dropped (start-up, see tracking_error_within_trial.m). Both signals are
%   centred within each trial before correlating (CENTRE_WITHIN = 'trial'),
%   so differences between trials, slow drifts over the session and
%   differences between conditions cannot create a correlation: only cycles of
%   the same trial are compared.
%
%   Statistics. One r map per participant (Fisher z). Across participants, a
%   cluster-based permutation test by sign flipping on each summary: t at every
%   point, clusters of |t| above the two-sided 5% threshold (4-connected in the
%   map), cluster mass against the maximum-mass null. Reference for the method:
%   Maris and Oostenveld (2007), J Neurosci Methods 164, 177-190 (cited from
%   memory, not re-checked here).
%
%   Save in code/coupling/checks/, open, press Run.
%   Outputs in <repo>/figures/Figure5/qc/
%     figure5_phase_crosscorr_<tag>.{pdf,png,mat}
%     figure5_phase_crosscorr_<tag>_report.txt
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/coupling/checks/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('figure5_phase_crosscorr');
end
addpath(fullfile(fileparts(fileparts(fileparts(thisFile))), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);
p = ersp_params();

%% Run-time choices
APPLY_QC          = true;      % cycle QC as in Figs 3/4
SKIP_FIRST_CYCLES = 2;         % start-up cycles dropped
CENTRE_WITHIN     = 'trial';   % 'trial' or 'condition'
BIN_PCT           = 0;         % phase bin width, % of cycle; 0 = every sample, no averaging
MAX_LAG_PCT       = 25;        % largest lag, % of cycle (as in Fig. 5)
N_PERM            = 5000;      % sign-flip permutations
ALPHA_CLUSTER     = 0.05;      % cluster-forming threshold, two-sided
RNG_SEED          = 11;
DO_STATS          = true;      % false: figures only, no thresholds, no permutation tests
PER_PARTICIPANT   = true;      % draw the per-participant figures
N_PERM_SUBJ       = 500;       % cycle shuffles per participant for its threshold
RUN_GROUP         = true;      % false stops after the per-participant figures

BANDS = C.bands;               % theta, alpha (the bands of Fig. 5)
bandNames = fieldnames(BANDS);
nCond = numel(C.conditions);
rs    = RandStream('twister', 'Seed', RNG_SEED);

TAG = sprintf('qc%s_skip%d_%s_bin%d', ternary(APPLY_QC, 'on', 'off'), ...
    SKIP_FIRST_CYCLES, CENTRE_WITHIN, BIN_PCT);
outDir = fullfile(C.files.figureDir, 'qc');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
fid = fopen(fullfile(outDir, ['figure5_phase_crosscorr_' TAG '_report.txt']), 'w');
say = @(varargin) emit([1 fid], varargin{:});
if fid > 0, cleanupReport = onCleanup(@() fclose(fid)); end
say('Phase-resolved cross-correlation across cycles, %s, %s\n', ...
    strrep(C.cluster, '_', ' '), char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
say('QC %s, first %d cycles skipped, centred within %s, bins %d%%, lags +/-%d%%\n\n', ...
    ternary(APPLY_QC, 'on', 'off'), SKIP_FIRST_CYCLES, CENTRE_WITHIN, BIN_PCT, MAX_LAG_PCT);


%% ===========================================================================
%  Step 1. Pairing, error, cluster membership
%  ===========================================================================
fprintf('Step 1/5  Loading the epoch pairing and the warped tracking error ...\n');
in = ensure_coupling_inputs(C, 'needPower', false, ...
    'rebuildPairing', false, 'rebuildError', false);
loaded = load(C.clusterICFile, 'SUBJECTS_ICS');
iClu   = find(strcmp(loaded.SUBJECTS_ICS(:, 1), C.cluster));
entry  = loaded.SUBJECTS_ICS{iClu, 2};
memberSubj = C.subjects(entry.Subjects(:));
memberIC   = double(entry.ICs(:));
[memberSubj, o] = sort(memberSubj);  memberIC = memberIC(o);


%% ===========================================================================
%  Step 2. Cycle-level error and band power (Fig. 3/4 pipeline), in phase bins
%  ===========================================================================
fprintf('Step 2/5  Cycle-level power per participant (Fig. 3/4 pipeline) ...\n');
Dc = {};
for si = 1:numel(memberSubj)
    sub = memberSubj(si);
    compVar = sprintf('comp%d', memberIC(si));
    fprintf('          S%d, %s ... ', sub, compVar);

    tf = load(fullfile(C.paths.icatimef, sprintf('S%d.icatimef', sub)), '-mat', ...
        compVar, 'times', 'freqs', 'trialinfo', 'parameters');
    z  = tf.(compVar);
    pw = real(z .* conj(z));
    tw    = tf.parameters{find(strcmp(tf.parameters, 'timewarpms'), 1) + 1};
    times = double(tf.times(:)).';
    keepT = times < tw(end);
    pw    = pw(:, keepT, :);
    pct   = 100 * (times(keepT) - tw(1)) / (tw(end) - tw(1));
    freqs = double(tf.freqs(:)).';
    conds  = cellfun(@to_num, {tf.trialinfo.cond}).';
    trials = cellfun(@to_num, {tf.trialinfo.trial}).';

    good = ~APPLY_QC & true(size(conds));
    for c = 1:nCond * APPLY_QC
        idx   = find(conds == C.conditions(c));
        cells = squeeze(num2cell(pw(:, :, idx), [1 2]));
        [~, isBad] = flag_bad_trials(cells, freqs, trials(idx), ...
            'HighBand', p.qc.highBand, 'RefBand', p.qc.refBand, ...
            'HotZ', p.qc.hotZ, 'Zth', p.qc.zThreshold, 'CorrType', p.qc.corrType);
        good(idx(~isBad)) = true;
    end
    meanTF = cell(1, nCond);
    for c = 1:nCond
        meanTF{c} = mean(pw(:, :, good & conds == C.conditions(c)), 3);
    end
    baseline = mean(mean(cat(3, meanTF{:}), 3), 2);

    iPair = find([in.pairing.subject] == sub, 1);
    iTrk  = find([in.trk.subject] == sub, 1);
    errCycle = nan(size(pw, 3), numel(in.axis.pct));
    cycNum   = nan(size(pw, 3), 1);
    [isKept, posInPair] = ismember((1:size(pw, 3)).', in.pairing(iPair).keepTF);
    [found, rowTrk] = ismember(in.pairing(iPair).pairs, in.trk(iTrk).trialEpoch, 'rows');
    for k = find(isKept).'
        j = posInPair(k);
        if found(j)
            errCycle(k, :) = in.trk(iTrk).error(rowTrk(j), :);
            cycNum(k)      = in.pairing(iPair).pairs(j, 2);
        end
    end
    if numel(in.axis.pct) ~= numel(pct) || max(abs(in.axis.pct(:).' - pct)) > 1e-6
        errCycle = interp1(in.axis.pct(:), errCycle.', pct(:), 'linear', NaN).';
    end

    use = good & all(isfinite(errCycle), 2) & cycNum > SKIP_FIRST_CYCLES;
    S = struct('subject', sub, 'cond', conds(use), 'trial', trials(use), ...
        'err', errCycle(use, :), 'pct', pct);
    for b = 1:numel(bandNames)
        fIdx = freqs >= BANDS.(bandNames{b})(1) & freqs < BANDS.(bandNames{b})(2);
        cyc  = 10*log10(pw(fIdx, :, use) ./ baseline(fIdx));
        S.(bandNames{b}) = reshape(mean(cyc, 1), size(cyc, 2), []).';   % nCycles x nT
    end
    Dc{end+1} = S; %#ok<SAGROW>
    fprintf('%d cycles used\n', sum(use));
end
D  = [Dc{:}];
nP = numel(D);

% phase bins on the 0-100 axis used in the figures
pct  = D(1).pct;
x    = (pct - pct(1)) / (pct(end) - pct(1)) * 100;
if BIN_PCT > 0                                   % average samples into bins
    edges = 0:BIN_PCT:100;
    bin   = discretize(x, edges);
    nB    = numel(edges) - 1;
    phi   = edges(1:end-1) + BIN_PCT/2;            % bin centres
    step  = BIN_PCT;
else                                             % every sample is its own phase
    bin   = 1:numel(x);
    nB    = numel(x);
    phi   = x;
    step  = x(2) - x(1);                         % about 0.75% of the cycle
end
lagsB = -round(MAX_LAG_PCT/step):round(MAX_LAG_PCT/step);
lagP  = lagsB * step;
nL    = numel(lagsB);
xEdge = (100*in.axis.warpFrac - pct(1)) / (pct(end) - pct(1)) * 100;
binMean = @(M) cell2mat(arrayfun(@(k) mean(M(:, bin == k), 2), 1:nB, 'UniformOutput', false));


%% ===========================================================================
%  Step 3. r(phase, lag) per participant
%  ===========================================================================
fprintf('Step 3/5  Correlations across cycles, per phase and lag ...\n');
for b = 1:numel(bandNames)
    Z.(bandNames{b}) = nan(nP, nB, nL);            % Fisher z
end
nCyc = zeros(nP, 1);
thrSubj = nan(nP, numel(bandNames));             % per-participant |r| threshold
rSubj = struct();
for si = 1:nP
    d  = D(si);
    E  = binMean(d.err);
    switch CENTRE_WITHIN
        case 'trial',     grp = findgroups(d.cond, d.trial);
        case 'condition', grp = findgroups(d.cond);
    end
    keep = ismember(grp, find(accumarray(grp, 1) >= 2));   % groups with >= 2 cycles
    E    = centre_by(E(keep, :), grp(keep));
    nCyc(si) = sum(keep);
    for b = 1:numel(bandNames)
        P = binMean(d.(bandNames{b}));
        P = centre_by(P(keep, :), grp(keep));
        rm = rmap(E, P, lagsB);
        % Clip before Fisher z WITHOUT touching NaN. min/max ignore NaN in
        % MATLAB, so min(NaN, 0.999999) returns 0.999999: the empty corners
        % (lags that leave the cycle) became r = 1. That was the red corners
        % and the inflated phase-averaged lag curve.
        rc = rm; rc(rc > 0.999999) = 0.999999; rc(rc < -0.999999) = -0.999999;
        Z.(bandNames{b})(si, :, :) = atanh(rc);
        rSubj.(bandNames{b}){si} = rm;
        if PER_PARTICIPANT && DO_STATS
            % Null for THIS participant: shuffle the cycles of the power within
            % each trial (group), recompute the whole map, keep its largest |r|.
            % The 95th percentile of that maximum is a threshold that controls
            % the error rate over the whole map.
            g2 = grp(keep); mx = zeros(N_PERM_SUBJ, 1);
            for ip2 = 1:N_PERM_SUBJ
                Ps = P;
                for gg = unique(g2).'
                    k = find(g2 == gg);
                    Ps(k, :) = P(k(randperm(rs, numel(k))), :);
                end
                mx(ip2) = max(abs(reshape(rmap(E, Ps, lagsB), [], 1)), [], 'omitnan');
            end
            thrSubj(si, b) = prctile(mx, 95);
        end
    end
end
say('Cycles per participant after centring: %s\n\n', mat2str(nCyc.'));

if PER_PARTICIPANT
    fprintf('Step 3b    Per-participant figures ...\n');
    say('Per participant: largest |r| in the map%s\n', ternary(DO_STATS, ' and its shuffle threshold (95%, whole map)', ''));
    for b = 1:numel(bandNames)
        band = bandNames{b};
        say('  %s\n', band);
        for si = 1:nP
            rm = rSubj.(band){si};
            [mx, im] = max(abs(rm(:)));
            [ip, il] = ind2sub(size(rm), im);
            say('    S%-3d  max |r| = %.3f at phase %.0f%%, lag %+.0f%%', D(si).subject, mx, phi(ip), lagP(il));
            if DO_STATS
                say('; threshold %.3f; %s', thrSubj(si, b), ternary(mx > thrSubj(si, b), 'EXCEEDS', 'within null'));
            end
            say('\n');
        end
        draw_subject_maps(rSubj.(band), thrSubj(:, b), D, nCyc, phi, lagP, step, band, ...
            outDir, ['figure5_phase_crosscorr_' TAG '_subjects_' band]);
        draw_subject_curves(rSubj.(band), thrSubj(:, b), D, phi, lagP, xEdge, band, ...
            outDir, ['figure5_phase_crosscorr_' TAG '_subjects_curves_' band]);
    end
    say('\n');
end
if ~RUN_GROUP
    fprintf('RUN_GROUP is false, stopping here.\n');
    return
end


%% ===========================================================================
%  Step 4. Group statistics
%  ===========================================================================
fprintf('Step 4/5  Group averages%s ...\n', ternary(DO_STATS, sprintf(' and cluster tests (%d sign flips)', N_PERM), ''));
i0 = find(lagsB == 0);
for b = 1:numel(bandNames)
    band = bandNames{b};
    Zb = Z.(band);
    R.(band).map  = tanh(squeeze(mean(Zb, 1, 'omitnan')));          % nB x nL
    R.(band).lag0 = squeeze(Zb(:, :, i0));                           % nP x nB
    R.(band).lagc = squeeze(mean(Zb, 2, 'omitnan'));                 % nP x nL
    if DO_STATS
        T.(band).map  = cluster_signflip(Zb, N_PERM, ALPHA_CLUSTER, rs);
        T.(band).lag0 = cluster_signflip(R.(band).lag0, N_PERM, ALPHA_CLUSTER, rs);
        T.(band).lagc = cluster_signflip(R.(band).lagc, N_PERM, ALPHA_CLUSTER, rs);
    else
        T.(band).map  = no_stats([nB nL]);
        T.(band).lag0 = no_stats([1 nB]);
        T.(band).lagc = no_stats([1 nL]);
    end

    say('%s\n', band);
    if DO_STATS
        say('  map:   %s\n', cluster_text(T.(band).map, phi, lagP));
        say('  lag 0: %s\n', cluster_text(T.(band).lag0, phi, []));
        say('  lags (phase-averaged): %s\n', cluster_text(T.(band).lagc, lagP, []));
    end
    m0 = tanh(mean(R.(band).lag0, 1, 'omitnan'));
    mc = tanh(mean(R.(band).lagc, 1, 'omitnan'));
    say('  r at lag 0 over phases: %+.3f to %+.3f;  r over lags (phase-averaged): %+.3f to %+.3f\n', ...
        min(m0), max(m0), min(mc), max(mc));
    say('  largest |r| in the group map: %.3f\n\n', max(abs(R.(band).map(:)), [], 'omitnan'));
end
save(fullfile(outDir, ['figure5_phase_crosscorr_' TAG '.mat']), 'Z', 'R', 'T', ...
    'phi', 'lagP', 'nCyc', '-v7');


%% ===========================================================================
%  Step 5. Figure
%  ===========================================================================
fprintf('Step 5/5  Drawing ...\n');
col = struct('theta', [0.29 0.25 0.63], 'alpha', [0.07 0.53 0.06]);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 36 10*numel(bandNames)]);
tl  = tiledlayout(fig, numel(bandNames), 3, 'TileSpacing', 'compact', 'Padding', 'compact');
allMap = cell2mat(cellfun(@(f) R.(f).map(:), bandNames, 'UniformOutput', false));
cl = max(abs(allMap), [], 'omitnan') * [-1 1];
letters = 'abcdefghi';

for b = 1:numel(bandNames)
    band = bandNames{b};
    c = col.(band);

    % a, r at lag 0 over phase
    ax = nexttile(tl); hold(ax, 'on');
    xline(ax, xEdge, '--', 'Color', [0.6 0.6 0.6]);
    yline(ax, 0, '-', 'Color', [0.8 0.8 0.8]);
    band_line(ax, phi, R.(band).lag0, c);
    mark_sig(ax, phi, T.(band).lag0.sig);
    xlim(ax, [0 100]); xticks(ax, 0:25:100);
    xlabel(ax, 'phase of the cycle (%)'); ylabel(ax, 'r across cycles');
    title(ax, sprintf('%s  %s, error and power at the same phase', letters(3*b-2), band), ...
        'FontWeight', 'normal', 'FontSize', 9);
    set(ax, 'Box', 'off', 'FontSize', 8);

    % b, the map
    ax = nexttile(tl); hold(ax, 'on');
    M = R.(band).map.';                                    % nL x nB
    Mshow = M; Mshow(isnan(Mshow)) = 0;                 % corners outside the cycle drawn as 0
    imagesc(ax, phi, lagP, Mshow, cl);
    colormap(ax, diverging_map());
    if any(T.(band).map.sig(:))
        contour(ax, phi, lagP, double(T.(band).map.sig.'), [0.5 0.5], 'k', 'LineWidth', 1.5);
    end
    yline(ax, 0, '--', 'Color', [0.3 0.3 0.3]);
    axis(ax, 'xy'); xlim(ax, [0 100]); ylim(ax, lagP([1 end]) + [-1 1]*step/2);
    xlabel(ax, 'phase of the error (%)'); ylabel(ax, 'lag of power (%), + = power later');
    cb = colorbar(ax); cb.Label.String = 'r';
    title(ax, sprintf('%s  %s, all phases and lags; %s', letters(3*b-1), band, ...
        p_text(T.(band).map)), 'FontWeight', 'normal', 'FontSize', 9);
    set(ax, 'FontSize', 8);

    % c, phase-averaged lag curve
    ax = nexttile(tl); hold(ax, 'on');
    xline(ax, 0, '--', 'Color', [0.6 0.6 0.6]);
    yline(ax, 0, '-', 'Color', [0.8 0.8 0.8]);
    band_line(ax, lagP, R.(band).lagc, c);
    mark_sig(ax, lagP, T.(band).lagc.sig);
    xlim(ax, lagP([1 end]));
    xlabel(ax, 'lag of power (%), + = power later'); ylabel(ax, 'r across cycles');
    title(ax, sprintf('%s  %s, averaged over phases; %s', letters(3*b), band, ...
        p_text(T.(band).lagc)), 'FontWeight', 'normal', 'FontSize', 9);
    set(ax, 'Box', 'off', 'FontSize', 8);
end
title(tl, sprintf(['%s. Correlation across cycles between tracking error at one phase and ' ...
    'power at the same or a later phase, within trial. Mean \\pm s.e.m. across %d participants; ' ...
    '%s'], strrep(C.cluster, '_', ' '), nP, ternary(DO_STATS, 'black = cluster p < 0.05', 'no statistics')), 'FontSize', 10);
exportgraphics(fig, fullfile(outDir, ['figure5_phase_crosscorr_' TAG '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, ['figure5_phase_crosscorr_' TAG '.png']), 'Resolution', 200);
fprintf('Written to %s\n', outDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================
function S = no_stats(dims)
%NO_STATS  Empty test result, so the figures draw without significance marks.
S = struct('n', NaN, 't', [], 'clusters', struct('idx', {}, 'mass', {}, 'p', {}), ...
    'sig', false(dims), 'minP', NaN);
end

function rm = rmap(E, P, lagsB)
%RMAP  r across cycles between error in bin ip and power in bin ip + lag.
nB = size(E, 2); rm = nan(nB, numel(lagsB));
for iL = 1:numel(lagsB)
    for ip = 1:nB
        jp = ip + lagsB(iL);
        if jp >= 1 && jp <= nB, rm(ip, iL) = corr_cols(E(:, ip), P(:, jp)); end
    end
end
end

function draw_subject_maps(rList, thr, D, nCyc, phi, lagP, binPct, band, outDir, name)
%DRAW_SUBJECT_MAPS  One map per participant, cells beyond the shuffle threshold outlined.
nP = numel(rList); nCol = 4; nRow = ceil(nP / nCol);
cl = max(cellfun(@(m) max(abs(m(:)), [], 'omitnan'), rList)) * [-1 1];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 36 8*nRow]);
tl  = tiledlayout(fig, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
for si = 1:nP
    ax = nexttile(tl); hold(ax, 'on');
    M = rList{si}.';
    Mshow = M; Mshow(isnan(Mshow)) = 0;                 % corners outside the cycle drawn as 0
    imagesc(ax, phi, lagP, Mshow, cl);
    colormap(ax, diverging_map());
    sig = abs(M) > thr(si);
    if any(sig(:)), contour(ax, phi, lagP, double(sig), [0.5 0.5], 'k', 'LineWidth', 1.4); end
    yline(ax, 0, '--', 'Color', [0.3 0.3 0.3]);
    axis(ax, 'xy'); xlim(ax, [0 100]); ylim(ax, lagP([1 end]) + [-1 1]*binPct/2);
    ttl = sprintf('S%d (%d cycles)  max |r| %.2f', D(si).subject, nCyc(si), max(abs(M(:)), [], 'omitnan'));
    if isfinite(thr(si)), ttl = sprintf('%s, thr %.2f', ttl, thr(si)); end
    title(ax, ttl, 'FontSize', 8, 'FontWeight', 'normal');
    set(ax, 'FontSize', 7);
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'r across cycles';
xlabel(tl, 'phase of the error (%)'); ylabel(tl, 'lag of power (%), + = power later');
title(tl, sprintf(['%s per participant: r across cycles (within trial) between error at one ' ...
    'phase and power at that phase + lag. Outline: |r| beyond the 95%% shuffle threshold ' ...
    'for the whole map'], band), 'FontSize', 10);
exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 200);
end

function draw_subject_curves(rList, thr, D, phi, lagP, xEdge, band, outDir, name)
%DRAW_SUBJECT_CURVES  Per participant, two panels: r at lag 0 over phase, and r
%   averaged over phases at each lag. Dotted lines: +/- the shuffle threshold.
nP = numel(rList); perRow = 2; nRow = ceil(nP / perRow);
i0 = find(lagP == 0);
yl = max(cellfun(@(m) max(abs(m(:)), [], 'omitnan'), rList)) * [-1.05 1.05];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 34 6*nRow]);
tl  = tiledlayout(fig, nRow, 2*perRow, 'TileSpacing', 'compact', 'Padding', 'compact');
for si = 1:nP
    rm = rList{si};
    ax = nexttile(tl); hold(ax, 'on');
    yline(ax, 0, '-', 'Color', [0.8 0.8 0.8]);
    if isfinite(thr(si)), yline(ax, [-thr(si) thr(si)], ':', 'Color', [0.4 0.4 0.4]); end
    xline(ax, xEdge, '--', 'Color', [0.6 0.6 0.6]);
    plot(ax, phi, rm(:, i0), '-', 'Color', [0.80 0.33 0.10], 'LineWidth', 1.5);
    xlim(ax, [0 100]); ylim(ax, yl); xticks(ax, 0:25:100);
    title(ax, sprintf('S%d, lag 0 over phase', D(si).subject), 'FontSize', 8, 'FontWeight', 'normal');
    set(ax, 'FontSize', 7, 'Box', 'off');
    ax = nexttile(tl); hold(ax, 'on');
    yline(ax, 0, '-', 'Color', [0.8 0.8 0.8]);
    if isfinite(thr(si)), yline(ax, [-thr(si) thr(si)], ':', 'Color', [0.4 0.4 0.4]); end
    xline(ax, 0, '--', 'Color', [0.6 0.6 0.6]);
    plot(ax, lagP, mean(rm, 1, 'omitnan'), '-', 'Color', [0.13 0.47 0.71], 'LineWidth', 1.5);
    xlim(ax, lagP([1 end])); ylim(ax, yl);
    title(ax, sprintf('S%d, mean over phases, by lag', D(si).subject), 'FontSize', 8, 'FontWeight', 'normal');
    set(ax, 'FontSize', 7, 'Box', 'off');
end
xlabel(tl, 'orange panels: phase of the cycle (%)   |   blue panels: lag of power (%), + = power later');
ylabel(tl, 'r across cycles (within trial)');
title(tl, sprintf(['%s per participant. Dotted: \\pm the 95%% shuffle threshold for the whole map ' ...
    '(the averaged curve is conservative against it)'], band), 'FontSize', 10);
exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 200);
end

function M = centre_by(M, grp)
%CENTRE_BY  Subtract each group's mean, column by column.
for g = unique(grp).'
    k = grp == g;
    M(k, :) = M(k, :) - mean(M(k, :), 1);
end
end

function r = corr_cols(a, b)
a = a - mean(a); b = b - mean(b);
r = sum(a .* b) / sqrt(sum(a.^2) * sum(b.^2));
end

function S = cluster_signflip(Zin, nPerm, alpha, rs)
%CLUSTER_SIGNFLIP  One-sample cluster test, any number of dimensions after the
%   first (participants). Clusters are 4-connected in 2D, contiguous in 1D.
%   NaN points (outside the lag range) never join a cluster.
sz = size(Zin); n0 = sz(1); dims = sz(2:end);
if numel(dims) == 1, dims = [1 dims]; end
Zr = reshape(Zin, n0, []);
okP = all(isfinite(Zr) | isnan(Zr), 2) & any(isfinite(Zr), 2);
Zr = Zr(okP, :); n = size(Zr, 1);
S = struct('n', n, 't', [], 'clusters', struct('idx', {}, 'mass', {}, 'p', {}), ...
    'sig', false(dims), 'minP', NaN);
if n < 3, return, end
thr = tinv(1 - alpha/2, n - 1);
tObs = tmap(Zr);
cl = find_clusters(reshape(tObs, dims), thr);
nullMax = zeros(nPerm, 1);
for i = 1:nPerm
    s  = sign(rand(rs, n, 1) - 0.5);
    cp = find_clusters(reshape(tmap(Zr .* s), dims), thr);
    if ~isempty(cp), nullMax(i) = max(abs([cp.mass])); end
end
for k = 1:numel(cl)
    cl(k).p = (1 + sum(nullMax >= abs(cl(k).mass))) / (nPerm + 1);
    if cl(k).p < 0.05, S.sig(cl(k).idx) = true; end
end
S.t = reshape(tObs, dims); S.clusters = cl;
if ~isempty(cl), S.minP = min([cl.p]); end
end

function t = tmap(Zr)
nOk = sum(isfinite(Zr), 1);
m   = mean(Zr, 1, 'omitnan');
sd  = std(Zr, 0, 1, 'omitnan');
t   = m ./ (sd ./ sqrt(nOk));
t(nOk < 3) = NaN;
end

function cl = find_clusters(t, thr)
%FIND_CLUSTERS  Supra-threshold clusters, positive and negative separately.
cl = struct('idx', {}, 'mass', {}, 'p', {});
for sgn = [1 -1]
    mask = sgn * t > thr;          % NaN gives false
    lab  = label4(mask);
    for k = 1:max(lab(:))
        idx = find(lab == k);
        cl(end+1) = struct('idx', idx(:).', 'mass', sum(t(idx)), 'p', NaN); %#ok<AGROW>
    end
end
end

function L = label4(mask)
%LABEL4  4-connected component labels, no toolbox needed.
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
parts = cell(1, numel(S.clusters));
for k = 1:numel(S.clusters)
    c = S.clusters(k);
    if isempty(ax2)
        parts{k} = sprintf('%.0f to %.0f, mass %+.1f, p = %.4f', ...
            ax1(min(c.idx)), ax1(max(c.idx)), c.mass, c.p);
    else
        [ip, il] = ind2sub(size(S.sig), c.idx);
        parts{k} = sprintf('phase %.0f-%.0f%%, lag %+.0f to %+.0f%%, mass %+.1f, p = %.4f', ...
            ax1(min(ip)), ax1(max(ip)), ax2(min(il)), ax2(max(il)), c.mass, c.p);
    end
end
s = sprintf('%s (n = %d)', strjoin(parts, '; '), S.n);
end

function s = p_text(S)
if isnan(S.n), s = 'no statistics';
elseif isempty(S.clusters), s = 'no cluster';
else, s = sprintf('smallest cluster p = %.3f', S.minP); end
end

function band_line(ax, xv, Zm, col)
ok = all(isfinite(Zm), 2);
m  = tanh(mean(Zm(ok, :), 1));
se = std(tanh(Zm(ok, :)), 0, 1) / sqrt(sum(ok));
fill(ax, [xv, fliplr(xv)], [m - se, fliplr(m + se)], col, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot(ax, xv, m, '-', 'Color', col, 'LineWidth', 1.6);
end

function mark_sig(ax, xv, sig)
if ~any(sig), return, end
yl = ylim(ax); y = yl(1) + 0.04 * diff(yl);
d = diff([0 sig(:).' 0]); st = find(d == 1); en = find(d == -1) - 1;
for k = 1:numel(st)
    plot(ax, xv([st(k) en(k)]), [y y], '-k', 'LineWidth', 4);
end
end

function cm = diverging_map()
n = 128;
b = [0.13 0.40 0.67]; w = [0.97 0.97 0.97]; r = [0.70 0.09 0.17];
cm = [interp1([0 1], [b; w], linspace(0, 1, n)); interp1([0 1], [w; r], linspace(0, 1, n))];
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
