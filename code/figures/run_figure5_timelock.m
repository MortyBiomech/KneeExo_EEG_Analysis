%RUN_FIGURE5_TIMELOCK  Time-locking of parieto-occipital power to knee speed
%   and tracking error, and the relation of tracking error to knee speed.
%
%   Statistics for the Results subsection "Parieto-occipital rhythms follow
%   the speed of the movement, not tracking performance" and its
%   supplementary figure. Replaces the second-harmonic lag and its t test.
%
%   Waveforms (one per participant, 0..99 % of the cycle)
%     Same cycles as Figure 5 (run_figure5): cycle-level QC, first
%     SKIP_FIRST_CYCLES cycles of each trial and familiarization cycles
%     excluded. Trial first: the cycles of each trial are averaged, then
%     the trials of each condition, then the three conditions with equal
%     weight. Power is averaged on the linear scale and converted to dB
%     per condition (log of the mean), as in Figures 3 to 5.
%
%   1  Time-locking (phase-shift null). For each participant, r between
%      power and a reference (knee speed or tracking error) at every
%      circular lag. Statistics: (a) mean r at zero lag across participants,
%      (b) peak of the group-mean r curve over lags of +/-MAX_LAG_PCT.
%      Null: each participant's power waveform shifted by an independent
%      random amount around the cycle, N_SHIFT times. This keeps the shape
%      of every waveform and removes only its timing. One-sided p.
%   2  Lag. Each participant's best lag within +/-MAX_LAG_PCT (positive =
%      power later). Because the signals repeat twice per cycle, lags are
%      treated as angles with a period of 50 % of the cycle. Common lag =
%      circular mean, 95 % interval by bootstrap over participants;
%      clustering of the lags = resultant length, tested against the same
%      phase-shift null.
%   3  Group-average waveforms. r between the participant-averaged power
%      and reference waveforms at zero lag and at the best lag. Descriptive
%      only, no p value (successive points are not independent).
%   4  Tracking error and knee speed (all participants with kinematics in
%      either parieto-occipital cache): per-participant r at zero and best
%      lag, lag of error behind speed, phase-shift test, error at the
%      slowest and fastest phases, a linear model error = floor +
%      slope x speed (the slope has units of time but is not a measured
%      delay), and the correlation across cycles (within trial) of
%      cycle-mean speed and cycle-mean error: (a) pooled over the cycles of
%      a participant after centering within trial, (b) per trial (trials
%      with >= MIN_TRIAL_CYCLES cycles), Fisher z averaged within participant.
%   5  Multiple comparisons. Holm correction over the 8 tests of each
%      statistic (2 clusters x 2 bands x 2 references), applied separately
%      to the zero-lag test, the peak test and the lag-clustering test.
%      The clustering test asks whether the individual lags are more
%      concentrated than under the null; it does not test whether the
%      common lag differs from zero (that is what the bootstrap interval
%      describes).
%   6  Harmonics (descriptive). First- and second-harmonic amplitudes of the
%      trial-first waveforms of knee angle, knee speed, tracking error,
%      theta and alpha power and the extensor and flexor EMG envelopes
%      (EMG normalized to the maximum of each participant's mean envelope),
%      and the second-harmonic share A2 / (A1 + A2), per cluster sample.
%      Replaces the harmonics of run_figure5 (cycles pooled within
%      condition); the harmonic-phase lag is no longer computed.
%
%   Inputs  data/derived/figure5_cycles_<cluster>.mat and
%           figure5_kinematics_<cluster>.mat (written by run_figure5).
%   Outputs <cfg.figures>/Figure5/timelock/
%           timelock_report.txt, timelock_participants_<cluster>.csv,
%           error_speed_participants.csv, timelock_results.mat
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figure5_timelock');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);

%% Settings
CLUSTERS    = {'Left_Parieto_Occipital', 'Right_Parieto_Occipital'};
BANDS       = {'theta', 'alpha'};
REFS        = {'spd', 'err'};          % knee speed, tracking error
MAX_LAG_PCT = 25;                      % lag window, % of cycle
N_SHIFT     = 20000;                   % random phase shifts per null
N_BOOT      = 10000;                   % bootstrap resamples for the common lag
EXTREME_PCT = 5;                       % % of phases taken as slowest / fastest
MIN_TRIAL_CYCLES = 4;                  % per-trial across-cycle r: minimum cycles per trial
HARM_SIGS = {'ang', 'spd', 'err', 'theta', 'alpha', 'emgExt', 'emgFlx'};
RNG_SEED    = 2026;
xu   = 0:99;  nU = numel(xu);
lags = -MAX_LAG_PCT:MAX_LAG_PCT;

outDir = fullfile(cfg.figures, 'Figure5', 'timelock');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
fid = fopen(fullfile(outDir, 'timelock_report.txt'), 'w');
cleanupReport = onCleanup(@() fclose(fid));
say = @(varargin) emit([1 fid], varargin{:});
say('Figure 5 time-locking, written %s (MATLAB %s)\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version('-release'));
say('Trial-first averaging, conditions weighted equally; lag window +/-%d %%; %d phase shifts; %d bootstrap resamples; seed %d\n', ...
    MAX_LAG_PCT, N_SHIFT, N_BOOT, RNG_SEED);
say('Lags: positive = the first signal later than the reference. p values one-sided; Holm-corrected values in the section MULTIPLE COMPARISONS.\n\n');

R = struct();
behav = struct('subject', {}, 'spd', {}, 'err', {}, 'durMs', {}, 'xcyc', {}, 'xcycTrial', {});

for ci = 1:numel(CLUSTERS)
    cl = CLUSTERS{ci};
    rs = RandStream('twister', 'Seed', RNG_SEED);
    fprintf('Step %d/%d  %s: loading caches ...\n', ci, numel(CLUSTERS) + 1, cl);
    [D, K, x] = load_cluster(cfg, cl);
    nP = numel(D);
    fprintf('          %d participants, building trial-first waveforms ...\n', nP);
    U = struct();
    for s = [BANDS, REFS]
        U.(s{1}) = nan(nP, nU);
    end
    durMs = nan(nP, 1);
    for si = 1:nP
        for s = [BANDS, REFS]
            isPow = any(strcmp(s{1}, BANDS));
            if isPow, v = D(si).([s{1} '_lin']);
            elseif strcmp(s{1}, 'err'), v = D(si).err;
            else, v = K(si).spd;
            end
            w = trial_first(v, D(si).cond, D(si).trial, C.conditions, isPow);
            U.(s{1})(si, :) = circ_resample(x, w, xu);
        end
        durMs(si) = median(K(si).durationMs);
    end
    % trial-first waveforms for the harmonic analysis (angle, EMG)
    UH = struct('spd', U.spd, 'err', U.err, 'theta', U.theta, 'alpha', U.alpha);
    for s = {'ang', 'emgExt', 'emgFlx'}
        UH.(s{1}) = nan(nP, nU);
        for si = 1:nP
            w = trial_first(K(si).(s{1}), D(si).cond, D(si).trial, C.conditions, false);
            if all(isnan(w)), continue, end
            UH.(s{1})(si, :) = circ_resample(x, w, xu);
        end
        if startsWith(s{1}, 'emg'), UH.(s{1}) = UH.(s{1}) ./ max(UH.(s{1}), [], 2); end
    end
    H = struct();
    for s = HARM_SIGS
        [a1, a2] = harmonics(UH.(s{1}));
        H.(s{1}) = struct('a1', a1, 'a2', a2, 'share', a2 ./ (a1 + a2));
    end
    R.(cl).H = H;
    subj = arrayfun(@(d) d.subject, D).';
    say('==== %s, n = %d (%s)\n', strrep(cl, '_', ' '), nP, ...
        strjoin(arrayfun(@(s) sprintf('S%d', s), subj, 'UniformOutput', false), ' '));
    say('Median cycle duration %.0f ms (participants %.0f to %.0f)\n\n', median(durMs), min(durMs), max(durMs));

    % keep the behavioral waveforms for step 4 (first cluster wins)
    for si = 1:nP
        if any([behav.subject] == subj(si)), continue, end
        behav(end+1) = struct('subject', subj(si), 'spd', U.spd(si, :), 'err', U.err(si, :), ...
            'durMs', durMs(si), 'xcyc', cycle_relation(D(si), K(si)), ...
            'xcycTrial', cycle_relation_trial(D(si), K(si), MIN_TRIAL_CYCLES)); %#ok<SAGROW>
    end

    T = table(subj, durMs, 'VariableNames', {'subject', 'cycle_ms'});
    say('%-18s %10s %8s %12s %8s | %16s %8s %22s | %24s\n', 'power vs ref', 'mean r(0)', 'p', ...
        'peak group r', 'p', 'lags cluster (R)', 'p', 'common lag % (95% CI)', 'group-average r, 0 / best');
    for b = BANDS
        for r = REFS
            fprintf('          %s vs %s, %d shifts ...\n', b{1}, r{1}, N_SHIFT);
            S = timelock(U.(b{1}), U.(r{1}), lags, N_SHIFT, N_BOOT, rs);
            S.lagMs = S.lag / 100 .* durMs;
            S.commonMs = S.common / 100 * median(durMs);
            R.(cl).([b{1} '_' r{1}]) = S;
            say('%-18s %10.3f %8.4f %8.3f@%+3d %8.4f | %16.3f %8.4f %+6.1f (%+5.1f to %+5.1f) | %10.3f / %.3f@%+d\n', ...
                sprintf('%s vs %s', b{1}, r{1}), S.r0mean, S.p0, S.peak, S.peakLag, S.pPeak, ...
                S.Rlag, S.pR, S.common, S.ci(1), S.ci(2), S.ga0, S.gaBest, S.gaLag);
            T.([b{1} '_' r{1} '_r0'])   = S.r0;
            T.([b{1} '_' r{1} '_rbest']) = S.rbest;
            T.([b{1} '_' r{1} '_lagpct']) = S.lag;
        end
    end
    say('Common lag in ms (median cycle duration): ');
    for b = BANDS
        for r = REFS
            say('%s vs %s %+.0f ms; ', b{1}, r{1}, R.(cl).([b{1} '_' r{1}]).commonMs);
        end
    end
    say('\nNull 95th percentiles: mean r(0) ');
    for b = BANDS, for r = REFS, say('%.2f ', R.(cl).([b{1} '_' r{1}]).q95_0); end, end
    say('; peak group r ');
    for b = BANDS, for r = REFS, say('%.2f ', R.(cl).([b{1} '_' r{1}]).q95Peak); end, end
    say('\n');
    % paired: lag vs speed minus lag vs error, per participant
    for b = BANDS
        dl = R.(cl).([b{1} '_spd']).lag - R.(cl).([b{1} '_err']).lag;
        [~, pp] = ttest(dl);
        say('%s, lag vs speed minus lag vs error: %+.1f +/- %.1f %% (mean +/- s.e.m.), paired t p = %.4f\n', ...
            b{1}, mean(dl), std(dl)/sqrt(numel(dl)), pp);
    end
    say('Harmonics of the trial-first waveforms (descriptive; mean +/- s.e.m. [range], n)\n');
    say('  %-7s %22s %22s %32s\n', 'signal', 'A(F0)', 'A(2F0)', 'share A2/(A1+A2)');
    for s = HARM_SIGS
        h = H.(s{1}); ok = isfinite(h.share);
        say('  %-7s %9.4f +/- %8.4f %9.4f +/- %8.4f %8.4f +/- %6.4f [%.3f, %.3f] n = %d\n', s{1}, ...
            mean(h.a1(ok)), sem(h.a1(ok)), mean(h.a2(ok)), sem(h.a2(ok)), mean(h.share(ok)), ...
            sem(h.share(ok)), min(h.share(ok)), max(h.share(ok)), sum(ok));
        T.(['share_' s{1}]) = h.share;
    end
    say('\n');
    writetable(T, fullfile(outDir, sprintf('timelock_participants_%s.csv', cl)));
    R.(cl).U = U; R.(cl).subjects = subj; R.(cl).durMs = durMs;
end

%% Step 3b. Multiple comparisons (Holm over the 8 tests of each statistic)
famLab = {}; P0 = []; PP = []; PR = [];
for ci = 1:numel(CLUSTERS)
    for b = BANDS
        for r = REFS
            S = R.(CLUSTERS{ci}).([b{1} '_' r{1}]);
            famLab{end+1} = sprintf('%-24s %-6s vs %s', strrep(CLUSTERS{ci}, '_', ' '), b{1}, r{1}); %#ok<SAGROW>
            P0(end+1) = S.p0; PP(end+1) = S.pPeak; PR(end+1) = S.pR; %#ok<SAGROW>
        end
    end
end
H0 = holm(P0); HP = holm(PP); HR = holm(PR);
say('==== MULTIPLE COMPARISONS: Holm over the 8 tests of each statistic (2 clusters x 2 bands x 2 references)\n');
say('p = (1 + count of null values >= observed) / (1 + %d); smallest attainable p = %.6g\n', N_SHIFT, 1 / (N_SHIFT + 1));
say('%-40s %12s %12s | %12s %12s | %12s %12s\n', 'test', 'r(0) p', 'Holm', 'peak p', 'Holm', 'cluster p', 'Holm');
for k = 1:numel(famLab)
    say('%-40s %12.6g %12.6g | %12.6g %12.6g | %12.6g %12.6g\n', famLab{k}, P0(k), H0(k), PP(k), HP(k), PR(k), HR(k));
end
say('Significant after Holm (alpha 0.05): r(0) %d of 8, peak %d of 8, lag clustering %d of 8\n', ...
    sum(H0 < 0.05), sum(HP < 0.05), sum(HR < 0.05));
PA = [P0, PP, PR]; HA = holm(PA);   % sensitivity: one family of all 24 tests (conservative; the three statistics are strongly dependent)
say('Sensitivity, Holm over all 24 tests as one family: significant %d of 24; tests with Holm(24) < 0.10:\n', sum(HA < 0.05));
labAll = [strcat({'r(0)    '}, famLab), strcat({'peak    '}, famLab), strcat({'cluster '}, famLab)];
for k = find(HA(:).' < 0.10)
    say('  %-50s p = %.6g, Holm(24) = %.6g\n', labAll{k}, PA(k), HA(k));
end
say('Lag clustering tests concentration of the individual lags; the bootstrap CI of the common lag, not this p value, describes whether the common lag differs from zero.\n\n');
for ci = 1:numel(CLUSTERS)
    k0 = (ci - 1) * 4;
    for j = 1:4
        nm = [BANDS{ceil(j/2)} '_' REFS{2 - mod(j, 2)}];
        R.(CLUSTERS{ci}).(nm).p0Holm = H0(k0 + j);
        R.(CLUSTERS{ci}).(nm).pPeakHolm = HP(k0 + j);
        R.(CLUSTERS{ci}).(nm).pRHolm = HR(k0 + j);
    end
end
R.holm = table(famLab.', P0.', H0, PP.', HP, PR.', HR, 'VariableNames', ...
    {'test', 'p_r0', 'p_r0_holm', 'p_peak', 'p_peak_holm', 'p_lagcluster', 'p_lagcluster_holm'});
writetable(R.holm, fullfile(outDir, 'timelock_pvalues_holm.csv'));

%% Step 4. Tracking error and knee speed
fprintf('Step %d/%d  Tracking error and knee speed ...\n', numel(CLUSTERS) + 1, numel(CLUSTERS) + 1);
rs = RandStream('twister', 'Seed', RNG_SEED);
[~, o] = sort([behav.subject]); behav = behav(o);
nB = numel(behav);
SP = vertcat(behav.spd); ER = vertcat(behav.err); dur = [behav.durMs].';
S = timelock(ER, SP, lags, N_SHIFT, N_BOOT, rs);
say('==== Tracking error vs knee speed, n = %d (%s)\n', nB, ...
    strjoin(arrayfun(@(b) sprintf('S%d', b.subject), behav, 'UniformOutput', false), ' '));
say('Per-participant r at zero lag %.3f +/- %.3f (mean +/- s.e.m.; range %.2f to %.2f); phase-shift p = %.1e (null 95th percentile %.2f)\n', ...
    S.r0mean, std(S.r0)/sqrt(nB), min(S.r0), max(S.r0), S.p0, S.q95_0);
say('Per-participant r at best lag %.3f +/- %.3f\n', mean(S.rbest), std(S.rbest)/sqrt(nB));
lagMs = S.lag / 100 .* dur;
say('Lag of error behind speed %+.1f +/- %.1f %% of cycle (%+.0f +/- %.0f ms); later in %d of %d; t p = %.4g\n', ...
    mean(S.lag), std(S.lag)/sqrt(nB), mean(lagMs), std(lagMs)/sqrt(nB), sum(S.lag > 0), nB, ttest_p(S.lag));
say('Group-average waveforms: r = %.3f at zero lag, %.3f at %+d %%\n', S.ga0, S.gaBest, S.gaLag);
nX = max(1, round(EXTREME_PCT / 100 * nU));
eSlow = nan(nB, 1); eFast = nan(nB, 1); b0 = nan(nB, 1); b1 = nan(nB, 1); r2 = nan(nB, 1);
for i = 1:nB
    [~, o] = sort(SP(i, :));
    eSlow(i) = mean(ER(i, o(1:nX))); eFast(i) = mean(ER(i, o(end-nX+1:end)));
    X = [ones(nU, 1), SP(i, :).'];
    beta = X \ ER(i, :).';
    res = ER(i, :).' - X * beta;
    b0(i) = beta(1); b1(i) = beta(2);
    r2(i) = 1 - sum(res.^2) / sum((ER(i, :) - mean(ER(i, :))).^2);
end
say('Error at the slowest %d %% of phases %.2f +/- %.2f deg, at the fastest %.2f +/- %.2f deg (ratio %.1f)\n', ...
    EXTREME_PCT, mean(eSlow), std(eSlow)/sqrt(nB), mean(eFast), std(eFast)/sqrt(nB), mean(eFast)/mean(eSlow));
say('Linear model error = floor + slope x speed: R^2 %.2f +/- %.2f, slope %.0f +/- %.0f ms (units of time, not a measured delay), floor %.2f +/- %.2f deg\n', ...
    mean(r2), std(r2)/sqrt(nB), 1000*mean(b1), 1000*std(b1)/sqrt(nB), mean(b0), std(b0)/sqrt(nB));
xc = [behav.xcyc].';
zc = atanh(xc);
say('Across cycles (centered within trial), cycle-mean speed vs cycle-mean error: r = %.3f (participants %.2f to %.2f), t on Fisher z p = %.3f\n', ...
    tanh(mean(zc)), min(xc), max(xc), ttest_p(zc));
[~, pz, ciz, stz] = ttest(zc);
say('  pooled: mean r %.3f +/- %.3f (s.e.m.), positive in %d of %d; back-transformed 95%% CI %.3f to %.3f; t(%d) = %.2f, p = %.4g\n', ...
    mean(xc), sem(xc), sum(xc > 0), nB, tanh(ciz(1)), tanh(ciz(2)), stz.df, stz.tstat, pz);
xt = [behav.xcycTrial].'; zt = atanh(xt);
[~, pz, ciz, stz] = ttest(zt);
say('  per trial (trials with >= %d cycles, Fisher z averaged within participant): r = %.3f (95%% CI %.3f to %.3f), mean r %.3f +/- %.3f (s.e.m.), range %.2f to %.2f; t(%d) = %.2f, p = %.4g\n\n', ...
    MIN_TRIAL_CYCLES, tanh(mean(zt)), tanh(ciz(1)), tanh(ciz(2)), mean(xt), sem(xt), min(xt), max(xt), stz.df, stz.tstat, pz);
TB = table([behav.subject].', dur, S.r0, S.rbest, S.lag, lagMs, eSlow, eFast, r2, 1000*b1, b0, xc, xt, ...
    'VariableNames', {'subject', 'cycle_ms', 'r0', 'rbest', 'lag_pct', 'lag_ms', 'err_slow_deg', ...
    'err_fast_deg', 'timing_R2', 'timing_offset_ms', 'floor_deg', 'r_across_cycles', 'r_across_cycles_per_trial'});
% timing_offset_ms is the error-speed slope b1 in ms (column name kept for the scripts that read it)
writetable(TB, fullfile(outDir, 'error_speed_participants.csv'));
R.errSpd = S; R.errSpdTable = TB;
save(fullfile(outDir, 'timelock_results.mat'), 'R', 'xu', 'lags', '-v7');
fprintf('Written to %s\n', outDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================
function [D, K, x] = load_cluster(cfg, cl)
%LOAD_CLUSTER  Figure 5 cycle caches; familiarization cycles removed.
c = load(fullfile(cfg.derived, sprintf('figure5_cycles_%s.mat', cl)), 'D', 'axisInfo');
k = load(fullfile(cfg.derived, sprintf('figure5_kinematics_%s.mat', cl)), 'K');
D = c.D; K = k.K;
assert(isequal(arrayfun(@(d) d.subject, D), arrayfun(@(q) q.subject, K)), 'Participants differ between caches');
if ~isfield(K, 'emgExt')            % muscle groups as in build_figure5_kinematics
    extIdx = find(contains(cfg.muscles, {'Vastus', 'Rectus'}));
    flxIdx = find(contains(cfg.muscles, {'Biceps', 'Gastro'}));
    for si = 1:numel(K)
        K(si).emgExt = mean(K(si).emgM(:, :, extIdx), 3);
        K(si).emgFlx = mean(K(si).emgM(:, :, flxIdx), 3);
    end
end
for si = 1:numel(D)
    keep = K(si).score > 0;
    D(si) = subset_rows(D(si), keep);
    K(si) = subset_rows(K(si), keep);
end
pct = c.axisInfo.pct;
x = (pct - pct(1)) / (pct(end) - pct(1)) * 100;
end

function w = trial_first(v, cond, trial, conds, isPow)
%TRIAL_FIRST  Mean over cycles per trial, then over trials per condition,
%   then over conditions with equal weight. Power: linear means, dB per
%   condition.
perCond = nan(numel(conds), size(v, 2));
for c = 1:numel(conds)
    inC = cond == conds(c);
    tr = unique(trial(inC));
    m = nan(numel(tr), size(v, 2));
    for t = 1:numel(tr)
        m(t, :) = mean(v(inC & trial == tr(t), :), 1, 'omitnan');
    end
    perCond(c, :) = mean(m, 1, 'omitnan');
end
if isPow, perCond = 10*log10(perCond); end
w = mean(perCond, 1, 'omitnan');
end

function r = cycle_relation(d, k)
%CYCLE_RELATION  r across cycles between cycle-mean speed and cycle-mean
%   error, both centered within trial.
g = findgroups(d.cond, d.trial);
s = mean(k.spd, 2, 'omitnan'); e = mean(d.err, 2, 'omitnan');
ms = accumarray(g, s, [], @mean); me = accumarray(g, e, [], @mean);
s = s - ms(g); e = e - me(g);
ok = isfinite(s) & isfinite(e);
r = corr(s(ok), e(ok));
end

function r = cycle_relation_trial(d, k, minCyc)
%CYCLE_RELATION_TRIAL  r between cycle-mean speed and cycle-mean error within
%   each trial with at least minCyc cycles; Fisher z averaged over trials,
%   returned as r.
g = findgroups(d.cond, d.trial);
s = mean(k.spd, 2, 'omitnan'); e = mean(d.err, 2, 'omitnan');
z = [];
for gi = 1:max(g)
    ii = g == gi & isfinite(s) & isfinite(e);
    if sum(ii) >= minCyc, z(end+1) = atanh(corr(s(ii), e(ii))); end %#ok<AGROW>
end
r = tanh(mean(z));
end

function [a1, a2] = harmonics(U)
%HARMONICS  Amplitudes of the first and second harmonic of each row (one row
%   is one period), c_k = (2/N) sum u(n) exp(-i 2 pi k n / N), as in run_figure5.
N = size(U, 2); n = 0:N-1;
a1 = abs((2/N) * (U * exp(-1i * 2*pi * 1 * n / N).'));
a2 = abs((2/N) * (U * exp(-1i * 2*pi * 2 * n / N).'));
end

function ph = holm(p)
%HOLM  Holm-adjusted p values, same order as p.
[ps, o] = sort(p(:)); m = numel(ps);
adj = min(1, cummax((m - (1:m).' + 1) .* ps));
ph = nan(m, 1); ph(o) = adj;
end

function s = sem(v)
v = v(isfinite(v)); s = std(v) / sqrt(numel(v));
end

function S = timelock(P, Rf, lags, nShift, nBoot, rs)
%TIMELOCK  Per-participant circular cross-correlation of P (rows) with the
%   reference Rf, and the phase-shift null.
[nP, nU] = size(P);
rAll = nan(nP, nU);                           % rAll(i, L+1): P shifted back by L (P later by L)
for i = 1:nP
    p = P(i, :); f = Rf(i, :);
    for L = 0:nU-1
        rAll(i, L+1) = corr_row(circshift(p, -L), f);
    end
end
lagIdx = mod(lags, nU) + 1;
S.r0 = rAll(:, 1);
S.r0mean = mean(S.r0);
gc = mean(rAll(:, lagIdx), 1);
[S.peak, j] = max(gc); S.peakLag = lags(j);
[S.rbest, jb] = max(rAll(:, lagIdx), [], 2);
S.lag = lags(jb).';
ang = 2*pi * S.lag / 50;
S.Rlag = abs(mean(exp(1i * ang)));
S.common = angle(mean(exp(1i * ang))) / (2*pi) * 50;
% null: participant i shifted by k_i, r'(L) = rAll(L - k_i)
n0 = nan(nShift, 1); nPk = n0; nR = n0;
for s = 1:nShift
    k = randi(rs, nU, nP, 1) - 1;
    idx = mod(lags - k, nU) + 1;              % nP x nLag
    rr = rAll(sub2ind([nP nU], repmat((1:nP).', 1, numel(lags)), idx));
    n0(s) = mean(rAll(sub2ind([nP nU], (1:nP).', mod(-k, nU) + 1)));
    nPk(s) = max(mean(rr, 1));
    [~, jj] = max(rr, [], 2);
    nR(s) = abs(mean(exp(1i * 2*pi * lags(jj) / 50)));
end
S.p0 = (1 + sum(n0 >= S.r0mean)) / (nShift + 1);
S.pPeak = (1 + sum(nPk >= S.peak)) / (nShift + 1);
S.pR = (1 + sum(nR >= S.Rlag)) / (nShift + 1);
S.q95_0 = quantile(n0, 0.95); S.q95Peak = quantile(nPk, 0.95);
% bootstrap of the common lag, deviations wrapped around the observed value
bm = nan(nBoot, 1);
for b = 1:nBoot
    ii = randi(rs, nP, nP, 1);
    m = angle(mean(exp(1i * ang(ii)))) / (2*pi) * 50;
    bm(b) = S.common + mod(m - S.common + 25, 50) - 25;
end
S.ci = quantile(bm, [0.025 0.975]);
% group-average waveforms, descriptive
gp = mean(P, 1); gf = mean(Rf, 1);
ga = arrayfun(@(L) corr_row(circshift(gp, -L), gf), lags);
S.ga0 = ga(lags == 0);
[S.gaBest, j] = max(ga); S.gaLag = lags(j);
S.rAll = rAll;
end

function r = corr_row(a, b)
a = a - mean(a); b = b - mean(b);
r = sum(a .* b) / sqrt(sum(a.^2) * sum(b.^2));
end

function p = ttest_p(v)
[~, p] = ttest(v);
end

function U = circ_resample(x, w, xu)
%CIRC_RESAMPLE  A row on the 0..100 axis onto the uniform circular grid xu.
xx = [x - 100, x, x + 100]; ww = [w, w, w];
[xx, iu] = unique(round(xx, 6)); ww = ww(iu);
U = interp1(xx, ww, xu, 'linear');
end

function S = subset_rows(S, keep)
n = numel(keep);
for f = fieldnames(S).'
    v = S.(f{1});
    if (isnumeric(v) || islogical(v)) && ndims(v) <= 3 && size(v, 1) == n && n > 1
        S.(f{1}) = v(keep, :, :);
    end
end
end

function emit(fids, varargin)
for f = fids
    if f > 0, fprintf(f, varargin{:}); end
end
end
