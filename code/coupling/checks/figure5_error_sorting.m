%FIGURE5_ERROR_SORTING  Does parieto-occipital power follow the error, or the cycle?
%
%   Two tests that need no residual correlation to understand.
%
%   Panel A, best against worst cycles
%     Within each trial, the movement cycles are ranked by their mean tracking
%     error. The worst quarter and the best quarter are averaged separately,
%     for error and for theta and alpha power, then averaged over trials,
%     conditions and participants.
%       brain follows the error   ->  the two power curves separate
%       brain follows the cycle   ->  the two power curves overlap
%     Ranking WITHIN a trial (SORT_WITHIN = 'trial') compares cycles a few
%     seconds apart, so slow drifts over the session (learning, electrode
%     changes) cannot create a difference. 'condition' ranks all cycles of a
%     condition together, for comparison.
%
%   Panel B, sudden misses
%     The error residual (error minus the condition-mean error at that phase)
%     is scanned for the first upward crossing of EVENT_K standard deviations
%     in each cycle: a moment where the marker clearly misses more than usual.
%     Power residuals (dB minus the condition-mean dB at that phase) are
%     averaged around these events and compared with control segments taken
%     at the SAME phase from cycles of the same condition with no event.
%       brain reacts to the miss  ->  power departs from control after lag 0
%       brain follows the cycle   ->  event and control overlap
%
%   Power is computed as for Figures 3 and 4 (compute_cluster_ersp): cycle QC
%   with flag_bad_trials, shared per-frequency baseline over the cycle and all
%   conditions, dB, then the band average. Each surviving cycle is kept as its
%   own observation. Tracking error (deg) comes from the same cycles through
%   the epoch pairing map; cycles without an error value are dropped.
%
%   Group statistics. Per participant, one difference curve (worst minus
%   best; event minus control). Across participants, a cluster-based
%   permutation test by sign flipping (Maris and Oostenveld 2007, J Neurosci
%   Methods 164, 177-190): t at every sample, clusters of |t| above the
%   two-sided 5% threshold, cluster mass against the maximum-mass null.
%   Theta and alpha are the tests of interest (2 analyses x 2 bands); beta and
%   30-45 Hz are artefact checks. p values are not corrected
%   across them.
%
%   Save in code/coupling/checks/, open, press Run.
%   Outputs in <repo>/figures/Figure5/qc/
%     figure5_error_sorting.{pdf,png}   two rows, panels A and B
%     figure5_error_sorting_report.txt  counts, clusters and p values
%     figure5_error_sorting.mat         every curve
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/coupling/checks/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('figure5_error_sorting');
end
addpath(fullfile(fileparts(fileparts(fileparts(thisFile))), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);
p = ersp_params();

%% Run-time choices
APPLY_QC          = true;     % cycle QC as in Figs 3/4; false keeps every cycle
SORT_WITHIN       = 'trial';  % 'trial' or 'condition'
QUANT             = 0.25;     % worst and best quarter
MIN_CYCLES        = 4;        % a trial needs this many cycles to be ranked
SKIP_FIRST_CYCLES = 2;        % drop the start-up: cycle 1 is ~2.4 deg and cycle 2 ~1.0 deg
                              % above the plateau (tracking_error_within_trial.m); 0 keeps all
EVENT_K           = 2;        % event threshold, SD of the error residual
EVENT_LOCK        = 'peak';   % 'onset': time 0 = first crossing of the threshold
                              % 'peak' : time 0 = largest error of that excursion
WIN_PCT           = [-15 30]; % event window, % of cycle around the event
MIN_EVENTS        = 10;       % a participant needs this many events (panel B)
N_PERM            = 5000;     % sign-flip permutations
ALPHA_CLUSTER     = 0.05;     % cluster-forming threshold, two-sided
RNG_SEED          = 7;

% Output names carry the settings, so runs with different choices sit side by side.
TAG = sprintf('_qc%s_%s_min%d_skip%d_%s_v4', ternary(APPLY_QC, 'on', 'off'), SORT_WITHIN, MIN_CYCLES, SKIP_FIRST_CYCLES, EVENT_LOCK);

% theta and alpha as in Figure 5, plus beta and a high band as artefact checks:
% a real theta effect stays in theta; muscle or eye artefacts rise in every band,
% most of all above 30 Hz.
BANDS = C.bands;
BANDS.beta = [14 30];
BANDS.high = [30 45];
bandNames = fieldnames(BANDS);
nCond     = numel(C.conditions);
outDir    = fullfile(C.files.figureDir, 'qc');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
rs = RandStream('twister', 'Seed', RNG_SEED);

fid = fopen(fullfile(outDir, ['figure5_error_sorting' TAG '_report.txt']), 'w');
say = @(varargin) emit([1 fid], varargin{:});
if fid > 0, cleanupReport = onCleanup(@() fclose(fid)); end
say('Figure 5 error sorting, %s, written %s\n', strrep(C.cluster, '_', ' '), ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
say('First %d cycles of each trial skipped\n', SKIP_FIRST_CYCLES);
say('Cycle QC %s; sorting within %s (min %d cycles), quantile %.2f; events at %.1f SD, window %d to %d%%\n\n', ...
    ternary(APPLY_QC, 'on', 'off'), SORT_WITHIN, MIN_CYCLES, QUANT, EVENT_K, WIN_PCT(1), WIN_PCT(2));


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
%  Step 2. Cycle-level error and band power, Fig. 3/4 pipeline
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

    % error per cycle through the pairing map
    iPair = find([in.pairing.subject] == sub, 1);
    iTrk  = find([in.trk.subject] == sub, 1);
    errCycle = nan(size(pw, 3), numel(in.axis.pct));
    cycNum   = nan(size(pw, 3), 1);          % position of the cycle in its trial
    [isKept, posInPair] = ismember((1:size(pw, 3)).', in.pairing(iPair).keepTF);
    [found, rowTrk] = ismember(in.pairing(iPair).pairs, in.trk(iTrk).trialEpoch, 'rows');
    for k = find(isKept).'
        j = posInPair(k);
        if found(j)
            errCycle(k, :) = in.trk(iTrk).error(rowTrk(j), :);
            cycNum(k)      = in.pairing(iPair).pairs(j, 2);   % epoch numbers start at 1 per trial
        end
    end
    if numel(in.axis.pct) ~= numel(pct) || max(abs(in.axis.pct(:).' - pct)) > 1e-6
        errCycle = interp1(in.axis.pct(:), errCycle.', pct(:), 'linear', NaN).';
    end

    use = good & all(isfinite(errCycle), 2) & cycNum > SKIP_FIRST_CYCLES;
    S = struct('subject', sub, 'pct', pct, 'cond', conds(use), ...
        'trial', trials(use), 'err', errCycle(use, :));
    for b = 1:numel(bandNames)
        fIdx = freqs >= BANDS.(bandNames{b})(1) & freqs < BANDS.(bandNames{b})(2);
        if ~any(fIdx)
            error('figure5_error_sorting:EmptyBand', 'No frequency bin in band %s (%g-%g Hz).', ...
                bandNames{b}, BANDS.(bandNames{b}));
        end
        cyc  = 10*log10(pw(fIdx, :, use) ./ baseline(fIdx));
        S.(bandNames{b}) = squeeze(mean(cyc, 1)).';          % nCycles x nT
    end
    Dc{end+1} = S; %#ok<SAGROW>
    fprintf('%d cycles used (of %d; %d removed by QC, %d without error)\n', ...
        sum(use), numel(use), sum(~good), sum(good & ~all(isfinite(errCycle), 2)));
end
D  = [Dc{:}];
nP = numel(D);
pct = D(1).pct;  nT = numel(pct);
x   = (pct - pct(1)) / (pct(end) - pct(1)) * 100;
xEdge = (100*in.axis.warpFrac - pct(1)) / (pct(end) - pct(1)) * 100;
pctPerSample = (pct(end) - pct(1)) / (nT - 1);
sigs = [{'err'}, bandNames(:).'];


%% ===========================================================================
%  Step 3. Panel A, worst against best cycles
%  ===========================================================================
fprintf('Step 3/5  Panel A, ranking cycles by error within %s ...\n', SORT_WITHIN);
for g = 1:numel(sigs)
    A.top.(sigs{g}) = nan(nP, nT);
    A.bot.(sigs{g}) = nan(nP, nT);
end
A.nPairs = zeros(nP, 1);

for si = 1:nP
    d = D(si);
    accTop = struct(); accBot = struct();
    for g = 1:numel(sigs), accTop.(sigs{g}) = []; accBot.(sigs{g}) = []; end
    for c = 1:nCond
        inCond = find(d.cond == C.conditions(c));
        if strcmp(SORT_WITHIN, 'trial')
            groups = arrayfun(@(u) inCond(d.trial(inCond) == u), ...
                unique(d.trial(inCond)).', 'UniformOutput', false);
        else
            groups = {inCond};
        end
        condTop = struct(); condBot = struct();
        for g = 1:numel(sigs), condTop.(sigs{g}) = []; condBot.(sigs{g}) = []; end
        for q = 1:numel(groups)
            k = groups{q};
            if numel(k) < MIN_CYCLES, continue, end
            [~, order] = sort(mean(d.err(k, :), 2));
            nq  = max(1, floor(QUANT * numel(k)));
            bot = k(order(1:nq));  top = k(order(end-nq+1:end));
            for g = 1:numel(sigs)
                condTop.(sigs{g})(end+1, :) = mean(d.(sigs{g})(top, :), 1);
                condBot.(sigs{g})(end+1, :) = mean(d.(sigs{g})(bot, :), 1);
            end
            A.nPairs(si) = A.nPairs(si) + 1;
        end
        for g = 1:numel(sigs)                          % equal weight per condition
            if ~isempty(condTop.(sigs{g}))
                accTop.(sigs{g})(end+1, :) = mean(condTop.(sigs{g}), 1);
                accBot.(sigs{g})(end+1, :) = mean(condBot.(sigs{g}), 1);
            end
        end
    end
    for g = 1:numel(sigs)
        if ~isempty(accTop.(sigs{g}))
            A.top.(sigs{g})(si, :) = mean(accTop.(sigs{g}), 1);
            A.bot.(sigs{g})(si, :) = mean(accBot.(sigs{g}), 1);
        end
    end
end

say('Panel A, worst %d%% against best %d%% of cycles (ranked within %s)\n', ...
    round(100*QUANT), round(100*QUANT), SORT_WITHIN);
say('  ranked groups per participant: %s\n', mat2str(A.nPairs.'));
for g = 1:numel(sigs)
    dA = A.top.(sigs{g}) - A.bot.(sigs{g});
    A.stats.(sigs{g}) = cluster_signflip(dA, N_PERM, ALPHA_CLUSTER, rs);
    report_clusters(say, sprintf('  %-6s worst - best', sigs{g}), A.stats.(sigs{g}), x);
    say('         mean difference over the cycle: %+.3f (range of participants %+.3f to %+.3f)\n', ...
        mean(dA(:), 'omitnan'), min(mean(dA, 2)), max(mean(dA, 2)));
end
say('\n');


%% ===========================================================================
%  Step 4. Panel B, power around sudden misses
%  ===========================================================================
fprintf('Step 4/5  Panel B, error events and phase-matched controls ...\n');
w    = round(WIN_PCT / pctPerSample);
lagI = w(1):w(2);
lagX = lagI * pctPerSample * 100 / (pct(end) - pct(1));   % on the 0-100 axis
nL   = numel(lagI);
for g = 1:numel(sigs)
    B.ev.(sigs{g}) = nan(nP, nL);
    B.ct.(sigs{g}) = nan(nP, nL);
end
B.nEvents = zeros(nP, 1);

for si = 1:nP
    d = D(si);
    evSeg = struct(); ctSeg = struct();
    for g = 1:numel(sigs), evSeg.(sigs{g}) = []; ctSeg.(sigs{g}) = []; end
    for c = 1:nCond
        k = find(d.cond == C.conditions(c));
        if numel(k) < 2*MIN_CYCLES, continue, end
        R = struct();
        for g = 1:numel(sigs)
            R.(sigs{g}) = d.(sigs{g})(k, :) - mean(d.(sigs{g})(k, :), 1);   % residual
        end
        thr = EVENT_K * std(R.err(:));
        tEv = zeros(numel(k), 1);
        for r = 1:numel(k)
            above = R.err(r, :) > thr;
            up    = find(above & ~[false, above(1:end-1)]);     % onsets
            cand  = up;
            if strcmp(EVENT_LOCK, 'peak')                        % peak of each excursion
                for u = 1:numel(up)
                    stop = find(~above(up(u):end), 1);
                    if isempty(stop), seg = up(u):nT; else, seg = up(u):(up(u) + stop - 2); end
                    [~, im]  = max(R.err(r, seg));
                    cand(u)  = seg(im);
                end
            end
            cand  = cand(cand + w(1) >= 1 & cand + w(2) <= nT);
            if ~isempty(cand), tEv(r) = cand(1); end
        end
        hasEv = find(tEv > 0);
        noEv  = find(tEv == 0);
        if isempty(hasEv) || isempty(noEv), continue, end
        % Control = the mean of ALL event-free cycles of this condition at the
        % same phase. One random control cycle per event made the result depend
        % on the draw (p moved from 0.07 to 0.005 between two runs).
        for r = hasEv.'
            for g = 1:numel(sigs)
                evSeg.(sigs{g})(end+1, :) = R.(sigs{g})(r, tEv(r) + lagI);
                ctSeg.(sigs{g})(end+1, :) = mean(R.(sigs{g})(noEv, tEv(r) + lagI), 1);
            end
        end
    end
    B.nEvents(si) = size(evSeg.err, 1);
    if B.nEvents(si) >= MIN_EVENTS
        for g = 1:numel(sigs)
            B.ev.(sigs{g})(si, :) = mean(evSeg.(sigs{g}), 1);
            B.ct.(sigs{g})(si, :) = mean(ctSeg.(sigs{g}), 1);
        end
    end
end

say('Panel B, events locked to the %s of the first excursion above %.1f SD, window %d to %d%%\n', EVENT_LOCK, ...
    EVENT_K, WIN_PCT(1), WIN_PCT(2));
say('  events per participant: %s (participants with >= %d: %d)\n', ...
    mat2str(B.nEvents.'), MIN_EVENTS, sum(B.nEvents >= MIN_EVENTS));
for g = 1:numel(sigs)
    dB_ = B.ev.(sigs{g}) - B.ct.(sigs{g});
    B.stats.(sigs{g}) = cluster_signflip(dB_, N_PERM, ALPHA_CLUSTER, rs);
    report_clusters(say, sprintf('  %-6s event - control', sigs{g}), B.stats.(sigs{g}), lagX);
end
say('\n');

save(fullfile(outDir, ['figure5_error_sorting' TAG '.mat']), 'A', 'B', 'x', 'lagX', ...
    'SORT_WITHIN', 'QUANT', 'EVENT_K', 'WIN_PCT', '-v7');


%% ===========================================================================
%  Step 5. Figure
%  ===========================================================================
fprintf('Step 5/5  Drawing ...\n');
colTop = [0.80 0.33 0.10];  colBot = [0.13 0.47 0.71];
colEv  = [0.80 0.33 0.10];  colCt  = [0.45 0.45 0.45];
units  = struct('err', 'tracking error (deg)');
unitsR = struct('err', 'error residual (deg)');
for b = 1:numel(bandNames)
    units.(bandNames{b})  = sprintf('%s power (dB)', bandNames{b});
    unitsR.(bandNames{b}) = sprintf('%s residual (dB)', bandNames{b});
end

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 12*numel(sigs) 20]);
tl  = tiledlayout(fig, 2, numel(sigs), 'TileSpacing', 'compact', 'Padding', 'compact');

for g = 1:numel(sigs)
    ax = nexttile(tl, g); hold(ax, 'on');
    xline(ax, xEdge, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    band_line(ax, x, A.bot.(sigs{g}), colBot, 'best 25% of cycles');
    band_line(ax, x, A.top.(sigs{g}), colTop, 'worst 25% of cycles');
    mark_clusters(ax, x, A.stats.(sigs{g}));
    xlim(ax, [0 100]); xticks(ax, 0:25:100);
    xlabel(ax, 'movement cycle (%)'); ylabel(ax, units.(sigs{g}));
    title(ax, sprintf('%s  %s', char('a' + g - 1), cluster_title(A.stats.(sigs{g}))), ...
        'FontWeight', 'normal', 'FontSize', 9);
    if g == 1, legend(ax, 'Location', 'best', 'Box', 'off'); end
    set(ax, 'FontSize', 8, 'Box', 'off');
end

for g = 1:numel(sigs)
    ax = nexttile(tl, numel(sigs) + g); hold(ax, 'on');
    xline(ax, 0, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    yline(ax, 0, '-', 'Color', [0.85 0.85 0.85], 'HandleVisibility', 'off');
    band_line(ax, lagX, B.ct.(sigs{g}), colCt, 'control, same phase');
    band_line(ax, lagX, B.ev.(sigs{g}), colEv, 'after a sudden miss');
    mark_clusters(ax, lagX, B.stats.(sigs{g}));
    xlim(ax, [lagX(1) lagX(end)]);
    xlabel(ax, sprintf('time from the %s of the miss (%% of cycle)', EVENT_LOCK)); ylabel(ax, unitsR.(sigs{g}));
    title(ax, sprintf('%s  %s', char('a' + numel(sigs) + g - 1), ...
        cluster_title(B.stats.(sigs{g}))), 'FontWeight', 'normal', 'FontSize', 9);
    if g == 1, legend(ax, 'Location', 'best', 'Box', 'off'); end
    set(ax, 'FontSize', 8, 'Box', 'off');
end
title(tl, sprintf(['%s. Top: worst vs best quarter of cycles, ranked within %s. ' ...
    'Bottom: residuals around error events (> %.1f SD) vs phase-matched controls. ' ...
    'Mean \\pm s.e.m. across participants; bars = clusters, p < 0.05'], ...
    strrep(C.cluster, '_', ' '), SORT_WITHIN, EVENT_K), 'FontSize', 10);

exportgraphics(fig, fullfile(outDir, ['figure5_error_sorting' TAG '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, ['figure5_error_sorting' TAG '.png']), 'Resolution', 200);
fprintf('Written to %s\n', outDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================
function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end

function v = to_num(x)
if isnumeric(x), v = double(x); else, v = str2double(x); end
end

function S = cluster_signflip(Dm, nPerm, alpha, rs)
%CLUSTER_SIGNFLIP  One-sample cluster permutation test by sign flipping.
%   Dm is nParticipants x nSamples. Returns the t curve, every observed
%   cluster with its mass and p, and a mask of the significant samples.
Dm = Dm(all(isfinite(Dm), 2), :);
n  = size(Dm, 1);
S  = struct('n', n, 't', nan(1, size(Dm, 2)), 'clusters', struct('idx', {}, 'mass', {}, 'p', {}), ...
    'sig', false(1, size(Dm, 2)), 'minP', NaN);
if n < 3, return, end
thr  = tinv(1 - alpha/2, n - 1);
tObs = tstat(Dm);
cl   = find_clusters(tObs, thr);
nullMax = zeros(nPerm, 1);
for i = 1:nPerm
    s  = sign(rand(rs, n, 1) - 0.5);
    cp = find_clusters(tstat(Dm .* s), thr);
    if ~isempty(cp), nullMax(i) = max(abs([cp.mass])); end
end
for k = 1:numel(cl)
    cl(k).p = (1 + sum(nullMax >= abs(cl(k).mass))) / (nPerm + 1);
    if cl(k).p < 0.05, S.sig(cl(k).idx) = true; end
end
S.t = tObs; S.clusters = cl;
if ~isempty(cl), S.minP = min([cl.p]); end
end

function t = tstat(Dm)
t = mean(Dm, 1) ./ (std(Dm, 0, 1) / sqrt(size(Dm, 1)));
end

function cl = find_clusters(t, thr)
cl = struct('idx', {}, 'mass', {}, 'p', {});
for sgn = [1 -1]
    above = sgn * t > thr;
    dd = diff([0 above 0]);
    st = find(dd == 1); en = find(dd == -1) - 1;
    for k = 1:numel(st)
        cl(end+1) = struct('idx', st(k):en(k), 'mass', sum(t(st(k):en(k))), 'p', NaN); %#ok<AGROW>
    end
end
end

function report_clusters(say, label, S, xax)
if isempty(S.clusters)
    say('%s: no cluster above threshold (n = %d)\n', label, S.n);
    return
end
for k = 1:numel(S.clusters)
    c = S.clusters(k);
    say('%s: cluster %.0f to %.0f%%, mass %+.1f, p = %.4f (n = %d)\n', ...
        label, xax(c.idx(1)), xax(c.idx(end)), c.mass, c.p, S.n);
end
end

function s = cluster_title(S)
if isempty(S.clusters), s = 'no cluster';
else, s = sprintf('smallest cluster p = %.3f', S.minP);
end
end

function band_line(ax, x, M, col, name)
ok = all(isfinite(M), 2);
m  = mean(M(ok, :), 1);
se = std(M(ok, :), 0, 1) / sqrt(sum(ok));
fill(ax, [x, fliplr(x)], [m - se, fliplr(m + se)], col, 'FaceAlpha', 0.18, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
plot(ax, x, m, '-', 'Color', col, 'LineWidth', 1.8, 'DisplayName', name);
end

function mark_clusters(ax, x, S)
if ~any(S.sig), return, end
yl = ylim(ax);
y  = yl(1) + 0.03 * diff(yl);
d  = diff([0 S.sig 0]); st = find(d == 1); en = find(d == -1) - 1;
for k = 1:numel(st)
    plot(ax, x([st(k) en(k)]), [y y], '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 4, ...
        'HandleVisibility', 'off');
end
end

function emit(fids, varargin)
for f = fids
    if f > 0, fprintf(f, varargin{:}); end
end
end
