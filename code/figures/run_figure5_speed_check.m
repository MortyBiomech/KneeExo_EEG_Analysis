%RUN_FIGURE5_SPEED_CHECK  Does parieto-occipital theta/alpha power follow knee SPEED?
%
%   Exploratory check for Figure 5 (Nov 2026). The cycle-locked theta/alpha
%   power of the parieto-occipital cluster shows two peaks per movement cycle,
%   knee angle shows one. Speed (the magnitude of angular velocity) also shows
%   two. This script attaches the kinematics and the EMG envelope to the very
%   same cycles that Figure 5 uses and asks five questions:
%
%     1  Shape. Group waveforms of knee angle, knee speed, target speed, EMG
%        envelope (all four muscles, and extensors and flexors separately),
%        tracking error, theta and alpha power on one cycle axis.
%     2  Harmonics. For every signal, the amplitude of the first (F0) and the
%        second (2F0) harmonic of the cycle, so "one peak" against "two peaks"
%        becomes a number, and the PHASE of the 2F0 component, which gives a
%        lag of the power relative to speed that does not depend on waveform
%        shape.
%     3  Lag. Circular cross-correlation between the participant-mean power
%        waveform and the participant-mean knee speed, target speed, EMG and
%        |angle - mid| waveforms. Positive lag = power later. Reported in % of
%        the cycle and in ms (participant median cycle duration).
%     4  Across cycles. Within-trial centred correlation between speed and
%        power at every phase and lag (as the Figure 5 supplementary maps do
%        for the error), and a mixed model of the per-cycle modulation depth
%        on per-cycle peak speed, EMG, error and duration.
%     5  Ocular leakage, time domain. The cluster component's own slow (< 4 Hz)
%        cycle-locked waveform from the epoched sources. A large F0 slow
%        potential in a posterior component would point at leakage of the
%        corneo-retinal dipole rather than an oscillatory modulation.
%
%   The eye-component check from the continuous datasets is a separate script,
%   run_figure5_eye_check.m, because it loads the 470 MB continuous sets.
%
%   Inputs
%     data/derived/figure5_cycles_<cluster>.mat   the Figure 5 cycle cache
%     data/derived/tracking_error_warped.mat     to recover trial and epoch
%     <raw>/6_Trials_Info_and_Epoched_data/sub-<n>/{Epochs_FlextoFlex_based,Trials_Info}.mat
%
%   Outputs, in <cfg.figures>/Figure5/speed_check/
%     speed_check_report.txt, speed_check_results.mat, and the figures
%     sc1_waveforms, sc2_harmonics, sc3_lags, sc4_across_cycles, sc5_slow_waveform
%   The per-cycle kinematics are cached in data/derived/figure5_kinematics_<cluster>.mat
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figure5_speed_check');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);
p = ersp_params();

%% Settings
USE_CACHE      = true;
MAX_LAG_PCT    = 25;      % half the period of the 2F0 component (see coupling_config)
N_PERM         = 2000;
ALPHA_CLUSTER  = 0.05;
RNG_SEED       = 2026;
SLOW_CUTOFF_HZ = 4;       % step 5, slow waveform of the component
TRANS_PCT      = 50;      % flexion to extension transition on the cycle axis

cacheFile = fullfile(cfg.derived, sprintf('figure5_cycles_%s.mat', C.cluster));
kinFile   = fullfile(cfg.derived, sprintf('figure5_kinematics_%s.mat', C.cluster));
outDir    = fullfile(C.files.figureDir, 'speed_check');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
rs = RandStream('twister', 'Seed', RNG_SEED);

fid = fopen(fullfile(outDir, 'speed_check_report.txt'), 'w');
say = @(varargin) emit([1 fid], varargin{:});
if fid > 0, cleanupReport = onCleanup(@() fclose(fid)); end
say('Speed check for Figure 5, %s, written %s\n\n', strrep(C.cluster, '_', ' '), ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));


%% ===========================================================================
%  Step 1. Cycle-level power (Figure 5 cache) and matching kinematics
%  ===========================================================================
if exist(cacheFile, 'file') ~= 2
    error('Run run_figure5.m first, the cycle cache %s is missing.', cacheFile);
end
cached = load(cacheFile, 'D', 'axisInfo');
D = cached.D; pct = cached.axisInfo.pct(:).'; nP = numel(D); nT = numel(pct);
x = (pct - pct(1)) / (pct(end) - pct(1)) * 100;         % Figure 5 x axis, 0..100
xEdge = (100*cached.axisInfo.warpFrac - pct(1)) / (pct(end) - pct(1)) * 100;

fprintf('Step 1/5  Kinematics and EMG of the Figure 5 cycles ...\n');
K = build_figure5_kinematics(D, C, cfg, cached.axisInfo, 'TransPct', TRANS_PCT, ...
    'SlowCutoffHz', SLOW_CUTOFF_HZ, 'CacheFile', kinFile, 'UseCache', USE_CACHE);
% Cycles of familiarisation trials (score 0) are dropped from D and K alike,
% as run_figure5.m does.
nZero = zeros(1, nP);
for si = 1:nP
    keep = K(si).score > 0;
    nZero(si) = sum(~keep);
    D(si) = subset_rows(D(si), keep);
    K(si) = subset_rows(K(si), keep);
end
say('Participants %d (%s)\n', nP, strjoin(arrayfun(@(d) sprintf('S%d', d.subject), D, 'UniformOutput', false), ' '));
say('Cycles per participant %s\n', mat2str(arrayfun(@(k) size(k.ang, 1), K)));
say('Median cycle duration per participant (ms) %s\n', mat2str(round(arrayfun(@(k) median(k.durationMs), K))));
say('Cycles of score-0 (familiarisation) trials removed: %s\n\n', mat2str(nZero));

% Extensor and flexor groups of the EMG (K.emgExt, K.emgFlx); the per-muscle
% envelopes are in K.emgM [nCycles x nT x nMuscles], in the order of cfg.muscles.
extIdx = K(1).extIdx; flxIdx = K(1).flxIdx;
say('Knee extensors: %s. Knee flexors: %s.\n\n', strjoin(cfg.muscles(extIdx), ', '), strjoin(cfg.muscles(flxIdx), ', '));

% Signals, all [nCycles x nT] per participant. Power: dB per cycle (D.theta,
% D.alpha) for correlations across cycles; LINEAR power for means over cycles,
% converted to dB after averaging (log of the mean, as Figure 5 does).
sigNames = {'ang', 'spd', 'tspd', 'emg', 'emgExt', 'emgFlx', 'err', 'theta', 'alpha'};
sigLabel = struct('ang', 'Knee angle (deg flexion)', 'spd', 'Knee speed (deg/s)', ...
    'tspd', 'Target speed (deg/s)', 'emg', 'EMG envelope, 4 muscles (mV)', ...
    'emgExt', 'EMG envelope, extensors (mV)', 'emgFlx', 'EMG envelope, flexors (mV)', ...
    'err', 'Tracking error (deg)', 'theta', 'Theta power (dB)', 'alpha', 'Alpha power (dB)');


%% ===========================================================================
%  Step 2. Participant-mean waveforms, harmonics, waveform-level lags
%  ===========================================================================
fprintf('Step 2/5  Waveforms, harmonics and lags ...\n');
W = struct();
for g = 1:numel(sigNames)
    W.(sigNames{g}) = nan(nP, nT);
end
for si = 1:nP
    d = D(si); k = K(si);
    W.ang(si, :)   = cond_mean(k.ang,  d.cond, C.conditions, false);
    W.spd(si, :)   = cond_mean(k.spd,  d.cond, C.conditions, false);
    W.tspd(si, :)  = cond_mean(k.tspd, d.cond, C.conditions, false);
    W.emg(si, :)   = cond_mean(k.emg,  d.cond, C.conditions, false);
    W.emgExt(si, :) = cond_mean(k.emgExt, d.cond, C.conditions, false);
    W.emgFlx(si, :) = cond_mean(k.emgFlx, d.cond, C.conditions, false);
    W.err(si, :)   = cond_mean(d.err,  d.cond, C.conditions, false);
    W.theta(si, :) = cond_mean(d.theta_lin, d.cond, C.conditions, true);
    W.alpha(si, :) = cond_mean(d.alpha_lin, d.cond, C.conditions, true);
end

% Uniform circular grid (0..99 %) for harmonics and circular lags. The cycle
% axis runs 2.9..99.9 %, so the wrap is interpolated across the last 3 % of
% the cycle, which is the flexion start where every signal is slowly varying.
xu = 0:1:99;
U = struct();
for g = 1:numel(sigNames)
    U.(sigNames{g}) = circ_resample(x, W.(sigNames{g}), xu);
end

% Harmonic content. Complex Fourier coefficient at k cycles per movement.
say('--- Harmonics of the participant-mean waveforms (group mean, s.e.m.) ---\n');
say('%-8s %12s %12s %12s %16s\n', 'signal', 'A(F0)', 'A(2F0)', 'A2F0/(A1+A2)', 'phase 2F0 (deg)');
H = struct();
for g = 1:numel(sigNames)
    s = sigNames{g};
    [a1, a2, ph2] = harmonics(U.(s));
    H.(s) = struct('a1', a1, 'a2', a2, 'ph2', ph2, 'ratio', a2 ./ (a1 + a2));
    say('%-8s %6.3f±%5.3f %6.3f±%5.3f %6.3f±%5.3f %8.1f±%5.1f\n', s, ...
        gmean(a1), sem(a1), gmean(a2), sem(a2), gmean(H.(s).ratio), sem(H.(s).ratio), ...
        rad2deg(circ_mean(ph2)), rad2deg(circ_sem(ph2)));
end
say('\n');

% Lag from the 2F0 phase alone: power phase minus reference phase, mapped to
% the lag of the power in % of the cycle (a 2F0 phase of 2*pi is 50 % of the
% cycle). Positive = power later.
say('--- Lag of power from the phase of the 2F0 component (positive = power later) ---\n');
say('    (for emgExt and emgFlx, which have one burst per cycle, the 2F0 phase is weak; see the burst timing below)\n');
refs = {'spd', 'tspd', 'emg', 'err', 'emgExt', 'emgFlx'};
for b = {'theta', 'alpha'}
    for r = 1:numel(refs)
        dph = wrapToPi(H.(b{1}).ph2 - H.(refs{r}).ph2);     % per participant
        lagPct = -dph / (2*pi) * 50;                         % see note in harmonics()
        lagMs  = lagPct / 100 .* arrayfun(@(k) median(k.durationMs), K).';
        [~, pv] = ttest(lagPct(isfinite(lagPct)));
        say('  %-5s vs %-4s lag %+6.1f ± %4.1f %% of cycle  (%+5.0f ± %3.0f ms); participants %s; t-test vs 0 p = %.3f\n', ...
            b{1}, refs{r}, gmean(lagPct), sem(lagPct), gmean(lagMs), sem(lagMs), ...
            mat2str(round(lagPct(:).', 1)), pv);
        LagH.(b{1}).(refs{r}) = lagPct;
    end
end
say('\n');

% Circular cross-correlation at the waveform level.
lags = -MAX_LAG_PCT:MAX_LAG_PCT;
say('--- Circular cross-correlation of participant-mean waveforms, lag of max r (positive = power later) ---\n');
XC = struct();
for b = {'theta', 'alpha'}
    for r = 1:numel(refs)
        rr = nan(nP, numel(lags));
        for si = 1:nP
            rr(si, :) = circ_xcorr(U.(refs{r})(si, :), U.(b{1})(si, :), lags);
        end
        [rmax, imax] = max(rr, [], 2);
        lagBest = lags(imax).'; lagBest(~isfinite(rmax)) = NaN;
        gm = mean(rr, 1, 'omitnan');
        [gmax, gi] = max(gm);
        XC.(b{1}).(refs{r}) = struct('r', rr, 'lagBest', lagBest, 'rmax', rmax, 'group', gm);
        say('  %-5s vs %-4s best lag per participant %+5.1f ± %4.1f %% (r_max %.2f ± %.2f); group curve peaks at %+d %% with r = %.2f; r at lag 0 = %.2f (n = %d)\n', ...
            b{1}, refs{r}, gmean(lagBest), sem(lagBest), gmean(rmax), sem(rmax), lags(gi), gmax, gm(lags == 0), sum(isfinite(rmax)));
    end
end
say('\n');

% Where are the power maxima and minima, compared with the speed maxima and
% the reversals? Using the group-mean waveforms on the uniform grid.
say('--- Extrema of the group-mean waveforms (%% of cycle; reversals at 0 and %d) ---\n', TRANS_PCT);
for g = 1:numel(sigNames)
    s = sigNames{g};
    m = mean(U.(s), 1, 'omitnan');                        % S10 has no EMG
    iMax = circ_extrema(m, 15); iMin = circ_extrema(-m, 15);
    say('  %-6s maxima at %s ; minima at %s\n', s, mat2str(iMax), mat2str(iMin));
end
say('\n');

% Per-muscle harmonics and burst positions. Each muscle fires once per cycle,
% so for the muscles the F0 share and the position of the maximum are the
% informative numbers, not the 2F0 phase.
say('--- EMG per muscle (participant means): harmonic amplitudes, 2F0 share and position of the maximum ---\n');
say('%-20s %12s %12s %12s %16s\n', 'muscle', 'A(F0)', 'A(2F0)', 'A2F0/(A1+A2)', 'max at (% cycle)');
HM = struct();
for mi = 1:numel(cfg.muscles)
    Wm = nan(nP, nT);
    for si = 1:nP
        Wm(si, :) = cond_mean(K(si).emgM(:, :, mi), D(si).cond, C.conditions, false);
    end
    Um = circ_resample(x, Wm, xu);
    [a1, a2] = harmonics(Um);
    [~, im] = max(Um, [], 2); pk = xu(im).'; pk(all(isnan(Um), 2)) = NaN;
    [mPk, sPk] = circ_pct(pk);
    HM.(cfg.muscles{mi}) = struct('W', Wm, 'a1', a1, 'a2', a2, 'ratio', a2 ./ (a1 + a2), 'peak', pk);
    say('%-20s %6.3f±%5.3f %6.3f±%5.3f %6.3f±%5.3f %8.1f±%5.1f\n', cfg.muscles{mi}, gmean(a1), sem(a1), ...
        gmean(a2), sem(a2), gmean(HM.(cfg.muscles{mi}).ratio), sem(HM.(cfg.muscles{mi}).ratio), mPk, sPk);
end

% Timing of each muscle group's burst against the NEAREST power peak, per
% participant. Positive = the power peak comes later than the burst peak.
say('\n--- Burst peak of each muscle group against the nearest power peak (participant means) ---\n');
BT = struct();
for g = {'emgExt', 'emgFlx'}
    for b = {'theta', 'alpha'}
        pkE = nan(nP, 1); dNear = nan(nP, 1);
        for si = 1:nP
            e = U.(g{1})(si, :); pw = U.(b{1})(si, :);
            if all(isnan(e)), continue, end
            [~, ie] = max(e); pkE(si) = xu(ie);
            pks = circ_extrema(pw, 15);                        % power maxima (one per half cycle in practice)
            if isempty(pks), continue, end
            dd = mod(pks - pkE(si) + 50, 100) - 50;            % signed circular distance in (-50, 50]
            [~, j] = min(abs(dd)); dNear(si) = dd(j);
        end
        [mE, sE] = circ_pct(pkE);
        [~, pv] = ttest(dNear(isfinite(dNear)));
        say('  %-6s vs %-5s burst peak at %4.1f ± %3.1f %%; nearest power peak %+5.1f ± %3.1f %% later (participants %s; t-test vs 0 p = %.3f, n = %d)\n', ...
            g{1}, b{1}, mE, sE, gmean(dNear), sem(dNear), mat2str(dNear(isfinite(dNear)).'), pv, sum(isfinite(dNear)));
        BT.(g{1}).(b{1}) = struct('pkE', pkE, 'dNear', dNear);
    end
end
say('\n');


%% ===========================================================================
%  Step 3. Across cycles: speed x power maps and per-cycle modulation depth
%  ===========================================================================
fprintf('Step 3/5  Across-cycle correlation maps and the depth model ...\n');
step  = x(2) - x(1);
lagsB = -round(MAX_LAG_PCT/step):round(MAX_LAG_PCT/step);
lagP  = lagsB * step;
mapRefs = {'spd', 'tspd', 'emg', 'emgExt', 'emgFlx'};
Zc = struct(); Rc = struct(); Tc = struct();
for b = {'theta', 'alpha'}
    for r = 1:numel(mapRefs)
        Zc.(b{1}).(mapRefs{r}) = nan(nP, nT, numel(lagsB));
    end
end
for si = 1:nP
    d = D(si); k = K(si);
    grp  = findgroups(d.cond, d.trial);
    keep = ismember(grp, find(accumarray(grp, 1) >= 2));
    for r = 1:numel(mapRefs)
        if startsWith(mapRefs{r}, 'emg') && all(isnan(k.emg(:))), continue, end
        X = centre_by(k.(mapRefs{r})(keep, :), grp(keep));
        for b = {'theta', 'alpha'}
            P  = centre_by(d.(b{1})(keep, :), grp(keep));
            rm = rmap(X, P, lagsB);
            rc = rm; rc(rc > 0.999999) = 0.999999; rc(rc < -0.999999) = -0.999999;   % keeps NaN (min/max would not)
            Zc.(b{1}).(mapRefs{r})(si, :, :) = atanh(rc);
        end
    end
end
say('--- Correlation ACROSS CYCLES (within trial) between a reference at one phase and power at the same phase + lag ---\n');
for b = {'theta', 'alpha'}
    for r = 1:numel(mapRefs)
        Z = Zc.(b{1}).(mapRefs{r});
        Rc.(b{1}).(mapRefs{r}) = tanh(squeeze(mean(Z, 1, 'omitnan')));
        Tc.(b{1}).(mapRefs{r}) = cluster_signflip(Z, N_PERM, ALPHA_CLUSTER, rs);
        R = Rc.(b{1}).(mapRefs{r});
        r0 = R(:, lagsB == 0);
        say('  %-5s vs %-4s r at lag 0: mean over phase %+.3f, range %+.3f to %+.3f; largest |r| in map %.3f; %s\n', ...
            b{1}, mapRefs{r}, mean(r0, 'omitnan'), min(r0), max(r0), max(abs(R(:)), [], 'omitnan'), ...
            cluster_text(Tc.(b{1}).(mapRefs{r}), x, lagP));
    end
end
say('\n');

% Per-cycle modulation depth. "Fast" phases: where the group-mean speed is
% above half its maximum; "slow" phases: the rest (reversals). Depth = mean
% per-cycle dB power in fast phases minus slow phases. Covariates per cycle:
% peak speed (deg/s, unwarped), EMG mean (mV), mean error (deg), duration (ms),
% trial number; all within-participant z-scored, by-participant random
% intercept, pressure as a factor.
mS = mean(W.spd, 1);
fast = mS > 0.5 * max(mS);
say('--- Per-cycle modulation depth model: depth = power(fast phases) - power(slow phases) ---\n');
say('Fast phases: %s (%d of %d samples)\n', phase_ranges(x, fast), sum(fast), nT);
say('Within-participant spread of the covariates (coefficient of variation across cycles, mean over participants): peak speed %.2f, EMG %.2f, error %.2f, duration %.2f\n', ...
    gmean(arrayfun(@(k) std(k.peakSpeed) / mean(k.peakSpeed), K)), ...
    gmean(arrayfun(@(k) std(mean(k.emg, 2), 'omitnan') / mean(mean(k.emg, 2), 'omitnan'), K)), ...
    gmean(arrayfun(@(d) std(mean(d.err, 2)) / mean(mean(d.err, 2)), D)), ...
    gmean(arrayfun(@(k) std(k.durationMs) / mean(k.durationMs), K)));
T = table();
for si = 1:nP
    d = D(si); k = K(si);
    n = size(d.err, 1);
    t = table(repmat(d.subject, n, 1), d.cond(:), d.trial(:), 'VariableNames', {'subject', 'cond', 'trial'});
    t.depthTheta = mean(d.theta(:, fast), 2) - mean(d.theta(:, ~fast), 2);
    t.depthAlpha = mean(d.alpha(:, fast), 2) - mean(d.alpha(:, ~fast), 2);
    t.peakSpeed  = k.peakSpeed(:);
    t.emgMean    = mean(k.emg, 2);
    t.emgExt     = mean(k.emgExt, 2);
    t.emgFlx     = mean(k.emgFlx, 2);
    t.errMean    = mean(d.err, 2);
    t.duration   = k.durationMs(:);
    T = [T; t]; %#ok<AGROW>
end
T.subject = categorical(T.subject);
T.cond    = categorical(T.cond);
zc = @(v) (v - mean(v, 'omitnan')) ./ std(v, 'omitnan');
for v = {'peakSpeed', 'emgMean', 'emgExt', 'emgFlx', 'errMean', 'duration', 'trial'}
    T.([v{1} '_z']) = nan(height(T), 1);
    for s = categories(T.subject).'
        k = T.subject == s{1};
        T.([v{1} '_z'])(k) = zc(T.(v{1})(k));
    end
end
LMM = struct();
for b = {'Theta', 'Alpha'}
    f1 = sprintf('depth%s ~ peakSpeed_z + errMean_z + duration_z + trial_z + cond + (1|subject)', b{1});
    f2 = sprintf('depth%s ~ peakSpeed_z + emgMean_z + errMean_z + duration_z + trial_z + cond + (1|subject)', b{1});
    f3 = sprintf('depth%s ~ peakSpeed_z + emgExt_z + emgFlx_z + errMean_z + duration_z + trial_z + cond + (1|subject)', b{1});
    m1 = fitlme(T, f1);
    m2 = fitlme(T(isfinite(T.emgMean_z), :), f2);
    m3 = fitlme(T(isfinite(T.emgMean_z), :), f3);
    LMM.(b{1}).noEMG = m1; LMM.(b{1}).withEMG = m2; LMM.(b{1}).withEMGgroups = m3;
    say('  %s depth, mean %+.3f dB (participants %s)\n', b{1}, mean(T.(['depth' b{1}])), ...
        mat2str(round(splitapply(@mean, T.(['depth' b{1}]), findgroups(T.subject)).', 2)));
    say('    model without EMG (n = %d cycles):\n', m1.NumObservations);
    print_coefs(say, m1);
    say('    model with EMG (n = %d cycles, S10 excluded):\n', m2.NumObservations);
    print_coefs(say, m2);
    say('    model with extensor and flexor EMG separately (n = %d cycles, S10 excluded):\n', m3.NumObservations);
    print_coefs(say, m3);
end
say('\n');

% Participant-level versions of the same questions (the mixed model above
% treats cycles as units, so its p-values are optimistic). Per participant,
% the correlation across cycles between depth and each covariate; Fisher z,
% one-sample t-test across participants. And the per-participant mean depth
% per condition, paired t-tests High vs Low and Medium vs Low.
nCond = numel(C.conditions);
say('--- Participant-level checks (n = %d) ---\n', nP);
for b = {'Theta', 'Alpha'}
    dep = ['depth' b{1}];
    for v = {'peakSpeed', 'emgMean', 'emgExt', 'emgFlx', 'errMean', 'duration', 'trial'}
        rr = nan(nP, 1);
        for si = 1:nP
            k = T.subject == categorical(D(si).subject);
            xk = T.(v{1})(k); yk = T.(dep)(k); ok = isfinite(xk) & isfinite(yk);
            if sum(ok) > 10, rr(si) = corr(xk(ok), yk(ok)); end
        end
        z = atanh(rr(isfinite(rr)));
        [~, pv] = ttest(z);
        say('  %s depth vs %-9s mean r across cycles %+.3f (participants %s), t-test on z p = %.3f (n = %d)\n', ...
            b{1}, v{1}, tanh(mean(z)), mat2str(round(rr.', 2)), pv, numel(z));
    end
    pc = nan(nP, nCond);
    for si = 1:nP
        for c = 1:nCond
            k = T.subject == categorical(D(si).subject) & T.cond == categorical(C.conditions(c));
            pc(si, c) = mean(T.(dep)(k));
        end
    end
    [~, pHL] = ttest(pc(:, 3), pc(:, 1)); [~, pML] = ttest(pc(:, 2), pc(:, 1));
    say('  %s depth per condition (mean ± s.e.m. dB): Low %.2f ± %.2f, Medium %.2f ± %.2f, High %.2f ± %.2f; High-Low %+.2f (p = %.3f), Medium-Low %+.2f (p = %.3f)\n', ...
        b{1}, mean(pc(:,1)), sem(pc(:,1)), mean(pc(:,2)), sem(pc(:,2)), mean(pc(:,3)), sem(pc(:,3)), ...
        mean(pc(:,3) - pc(:,1)), pHL, mean(pc(:,2) - pc(:,1)), pML);
end
say('\n');


%% ===========================================================================
%  Step 4. Slow (< 4 Hz) cycle-locked waveform of the cluster component itself
%  ===========================================================================
fprintf('Step 4/5  Slow waveform of the component from the epoched sources ...\n');
SW = nan(nP, nT);      % participant-mean slow waveform, cycle-locked (uV, sign of the component)
SWabs = nan(nP, 1);    % its peak-to-peak amplitude
for si = 1:nP
    k = K(si);
    SW(si, :) = mean(k.slow, 1, 'omitnan');
    SWabs(si) = max(SW(si, :)) - min(SW(si, :));
end
[a1s, a2s] = harmonics(circ_resample(x, SW, xu));
say('--- Slow (< %g Hz) cycle-locked waveform of the component (time domain) ---\n', SLOW_CUTOFF_HZ);
say('  peak-to-peak of the participant means (a.u.): %s\n', mat2str(round(SWabs.', 2)));
say('  F0 amplitude %.3f ± %.3f, 2F0 amplitude %.3f ± %.3f; 2F0/(F0+2F0) = %.2f ± %.2f\n', ...
    mean(a1s), sem(a1s), mean(a2s), sem(a2s), mean(a2s ./ (a1s + a2s)), sem(a2s ./ (a1s + a2s)));
say('  Sign of the component is arbitrary per participant, so only the magnitude and the harmonic ratio are comparable.\n\n');

save(fullfile(outDir, 'speed_check_results.mat'), 'W', 'U', 'H', 'HM', 'BT', 'LagH', 'XC', 'Rc', 'Tc', ...
    'x', 'xu', 'lags', 'lagP', 'xEdge', 'T', 'SW', 'fast', '-v7');


%% ===========================================================================
%  Step 5. Figures
%  ===========================================================================
fprintf('Step 5/5  Drawing ...\n');
evX = [0 xEdge 100];
colT = [0.29 0.25 0.63]; colA = [0.07 0.53 0.06]; colS = [0.85 0.33 0.10]; colTg = [0.3 0.3 0.3];
colE = [0.0 0.45 0.74]; colM = [0.49 0.18 0.56]; colExt = [0.64 0.08 0.18]; colFlx = [0.93 0.69 0.13];

% ---- sc1: waveforms ---------------------------------------------------------
f1 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 30 18]);
tl = tiledlayout(f1, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
band_line(ax, x, W.ang, colTg, 1.2); ylabel(ax, 'Knee angle (deg flexion)'); title(ax, 'Knee angle', 'FontWeight', 'normal');
cyc_axes(ax, evX);
ax = nexttile(tl); hold(ax, 'on');
band_line(ax, x, W.spd, colS, 1.2); band_line(ax, x, W.tspd, colTg, 1.0);
ylabel(ax, 'Speed (deg/s)'); title(ax, 'Knee speed (orange), target speed (grey)', 'FontWeight', 'normal');
cyc_axes(ax, evX);
ax = nexttile(tl); hold(ax, 'on');
hh = [band_line(ax, x, W.emgExt, colExt, 1.2), band_line(ax, x, W.emgFlx, colFlx, 1.2), band_line(ax, x, W.emg, colM, 0.8)];
legend(ax, hh, {'Extensors', 'Flexors', 'All four'}, 'Location', 'best', 'Box', 'off');
ylabel(ax, 'EMG envelope (mV)'); title(ax, 'EMG envelope, right leg', 'FontWeight', 'normal');
cyc_axes(ax, evX);
ax = nexttile(tl); hold(ax, 'on');
band_line(ax, x, W.err, colE, 1.2); ylabel(ax, 'Tracking error (deg)'); title(ax, 'Tracking error', 'FontWeight', 'normal');
cyc_axes(ax, evX);
ax = nexttile(tl); hold(ax, 'on');
band_line(ax, x, W.theta, colT, 1.2); band_line(ax, x, W.alpha, colA, 1.2);
ylabel(ax, 'Power (dB)'); title(ax, 'Theta (purple), alpha (green)', 'FontWeight', 'normal');
cyc_axes(ax, evX);
ax = nexttile(tl); hold(ax, 'on');     % everything z-scored on one axis
zz = @(M) (M - mean(M, 2)) ./ std(M, 0, 2);
hh = [band_line(ax, x, zz(W.spd), colS, 1.2), band_line(ax, x, zz(W.emg), colM, 1.0), ...
      band_line(ax, x, zz(W.theta), colT, 1.2), band_line(ax, x, zz(W.alpha), colA, 1.2), ...
      band_line(ax, x, zz(W.err), colE, 0.8)];
legend(ax, hh, {'Knee speed', 'EMG', 'Theta', 'Alpha', 'Error'}, 'Location', 'best', 'Box', 'off');
ylabel(ax, 'z (within participant)'); title(ax, 'All signals, standardised', 'FontWeight', 'normal');
cyc_axes(ax, evX);
xlabel(tl, 'Movement cycle (%)');
title(tl, sprintf('%s: participant-mean waveforms, group mean +/- s.e.m. (n = %d)', strrep(C.cluster, '_', ' '), nP));
save_all(f1, outDir, 'sc1_waveforms');

% ---- sc2: harmonics ---------------------------------------------------------
f2 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 22 9]);
tl = tiledlayout(f2, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
rat = cell2mat(cellfun(@(s) H.(s).ratio(:), sigNames, 'UniformOutput', false));
boxchart(ax, rat); set(ax, 'XTick', 1:numel(sigNames), 'XTickLabel', sigNames);
yline(ax, 0.5, ':k'); ylabel(ax, 'A(2F0) / (A(F0) + A(2F0))'); ylim(ax, [0 1]);
title(ax, 'Second-harmonic share per participant', 'FontWeight', 'normal');
ax = nexttile(tl); hold(ax, 'on');
for b = {'theta', 'alpha'}
    for r = 1:numel(refs)
        v = LagH.(b{1}).(refs{r});
        xc = find(strcmp(refs, refs{r})) + 0.2 * (strcmp(b{1}, 'alpha') * 2 - 1);
        c = colT; if strcmp(b{1}, 'alpha'), c = colA; end
        scatter(ax, xc + 0.05*randn(size(v)), v, 18, c, 'filled', 'MarkerFaceAlpha', 0.6);
        errorbar(ax, xc, mean(v), sem(v), 'o', 'Color', c, 'MarkerFaceColor', c, 'LineWidth', 1.2, 'CapSize', 6);
    end
end
yline(ax, 0, ':k'); yline(ax, 25, '--', 'Color', [0.6 0.6 0.6]); yline(ax, -25, '--', 'Color', [0.6 0.6 0.6]);
set(ax, 'XTick', 1:numel(refs), 'XTickLabel', refs); ylabel(ax, 'Lag of power (% of cycle)');
title(ax, 'Lag from the 2F0 phase (theta purple, alpha green; +/-25 = reversal-locked)', 'FontWeight', 'normal');
save_all(f2, outDir, 'sc2_harmonics');

% ---- sc3: circular cross-correlation curves --------------------------------
f3 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 24 9]);
tl = tiledlayout(f3, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for b = {'theta', 'alpha'}
    ax = nexttile(tl); hold(ax, 'on');
    cols = {colS, colTg, colM, colE, colExt, colFlx};
    hh = [];
    for r = 1:numel(refs)
        hh(end+1) = band_line(ax, lags, XC.(b{1}).(refs{r}).r, cols{r}, 1.2); %#ok<AGROW>
    end
    xline(ax, 0, ':k'); yline(ax, 0, ':k');
    legend(ax, hh, refs, 'Location', 'best', 'Box', 'off');
    xlabel(ax, 'Lag of power (% of cycle, + = power later)'); ylabel(ax, 'r (circular, waveform level)');
    title(ax, sprintf('%s power', b{1}), 'FontWeight', 'normal');
end
save_all(f3, outDir, 'sc3_lags');

% ---- sc4: across-cycle maps -------------------------------------------------
f4 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 44 14]);
tl = tiledlayout(f4, 2, numel(mapRefs), 'TileSpacing', 'compact', 'Padding', 'compact');
lims = 0;
for b = {'theta', 'alpha'}, for r = 1:numel(mapRefs), lims = max(lims, max(abs(Rc.(b{1}).(mapRefs{r})(:)), [], 'omitnan')); end, end
for b = {'theta', 'alpha'}
    for r = 1:numel(mapRefs)
        ax = nexttile(tl); hold(ax, 'on');
        R = Rc.(b{1}).(mapRefs{r}); M = R.'; M(isnan(M)) = 0;
        imagesc(ax, x, lagP, M, [-lims lims]); colormap(ax, ersp_colormap());
        Tm = Tc.(b{1}).(mapRefs{r});
        if any(Tm.sig(:)), contour(ax, x, lagP, double(Tm.sig.'), [0.5 0.5], 'LineColor', 'k', 'LineWidth', 1); end
        yline(ax, 0, ':', 'Color', [0.3 0.3 0.3]); xline(ax, xEdge, '--', 'Color', [0.5 0.5 0.5]);
        axis(ax, 'xy'); xlim(ax, [0 100]); ylim(ax, lagP([1 end]));
        xlabel(ax, sprintf('Phase of %s (%%)', mapRefs{r})); ylabel(ax, sprintf('Lag of %s power (%%)', b{1}));
        title(ax, sprintf('%s x %s, r across cycles', mapRefs{r}, b{1}), 'FontWeight', 'normal');
        if r == numel(mapRefs), cb = colorbar(ax); cb.Label.String = 'r'; end
    end
end
save_all(f4, outDir, 'sc4_across_cycles');

% ---- sc5: slow waveform of the component -------------------------------------
f5 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 26 9]);
tl = tiledlayout(f5, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
plot(ax, x, SW.', 'Color', [0.5 0.5 0.5 0.6]); plot(ax, x, mean(abs(SW), 1), 'k', 'LineWidth', 1.5);
cyc_axes(ax, evX); xlabel(ax, 'Movement cycle (%)'); ylabel(ax, 'Component, < 4 Hz (a.u.)');
title(ax, 'Slow cycle-locked waveform per participant (grey), mean |.| (black)', 'FontWeight', 'normal');
ax = nexttile(tl); hold(ax, 'on');
zs = (SW - mean(SW, 2)) ./ std(SW, 0, 2);
zs = zs .* sign(sum(zs .* mean(zz(W.ang), 1), 2));     % align sign to the angle for display only
hh = [band_line(ax, x, zs, [0.2 0.2 0.2], 1.4), band_line(ax, x, zz(W.ang), colTg, 0.8), ...
      band_line(ax, x, zz(W.alpha), colA, 1.0)];
legend(ax, hh, {'Component slow waveform (sign-aligned to angle)', 'Knee angle', 'Alpha power'}, 'Location', 'best', 'Box', 'off');
cyc_axes(ax, evX); xlabel(ax, 'Movement cycle (%)'); ylabel(ax, 'z');
title(ax, 'Does the component carry an F0 slow potential?', 'FontWeight', 'normal');
save_all(f5, outDir, 'sc5_slow_waveform');

% ---- sc6: EMG split into extensors and flexors -------------------------------
f6 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 32 9]);
tl = tiledlayout(f6, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
hh = []; mcol = lines(numel(cfg.muscles));
for mi = 1:numel(cfg.muscles)
    hh(end+1) = band_line(ax, x, zz(HM.(cfg.muscles{mi}).W), mcol(mi, :), 1.1); %#ok<AGROW>
end
legend(ax, hh, strrep(cfg.muscles, '_', ' '), 'Location', 'best', 'Box', 'off');
ylabel(ax, 'z (within participant)'); title(ax, 'EMG envelope per muscle', 'FontWeight', 'normal'); cyc_axes(ax, evX);
ax = nexttile(tl); hold(ax, 'on');
hh = [band_line(ax, x, zz(W.emgExt), colExt, 1.3), band_line(ax, x, zz(W.emgFlx), colFlx, 1.3), ...
      band_line(ax, x, zz(W.spd), colS, 0.9), band_line(ax, x, zz(W.theta), colT, 1.2), band_line(ax, x, zz(W.alpha), colA, 1.2)];
legend(ax, hh, {'Extensors', 'Flexors', 'Knee speed', 'Theta', 'Alpha'}, 'Location', 'best', 'Box', 'off');
ylabel(ax, 'z'); title(ax, 'Muscle groups against speed and power', 'FontWeight', 'normal'); cyc_axes(ax, evX);
ax = nexttile(tl); hold(ax, 'on');
kx = 0;
for g = {'emgExt', 'emgFlx'}
    for b = {'theta', 'alpha'}
        kx = kx + 1; v = BT.(g{1}).(b{1}).dNear; v = v(isfinite(v));
        c = colT; if strcmp(b{1}, 'alpha'), c = colA; end
        scatter(ax, kx + 0.05*randn(size(v)), v, 18, c, 'filled', 'MarkerFaceAlpha', 0.6);
        errorbar(ax, kx, mean(v), sem(v), 'o', 'Color', c, 'MarkerFaceColor', c, 'LineWidth', 1.2, 'CapSize', 6);
    end
end
yline(ax, 0, ':k'); set(ax, 'XTick', 1:4, 'XTickLabel', {'ext / theta', 'ext / alpha', 'flx / theta', 'flx / alpha'});
ylabel(ax, 'Nearest power peak minus burst peak (% of cycle)'); title(ax, 'Burst to power-peak interval', 'FontWeight', 'normal');
save_all(f6, outDir, 'sc6_emg_groups');

fprintf('Written to %s\n', outDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================
function idx = circ_extrema(m, minDist)
%CIRC_EXTREMA  Zero-based positions (0..N-1) of local maxima of a periodic row,
%   keeping only maxima that are the largest within +/- minDist samples.
N = numel(m); idx = [];
for i = 1:N
    nb = mod((i-1) + (-minDist:minDist), N) + 1;
    if m(i) >= max(m(nb)) && m(i) > min(m(nb))
        idx(end+1) = i - 1; %#ok<AGROW>
    end
end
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

function m = cond_mean(M, cond, conditions, isPow)
%COND_MEAN  Mean over cycles with the three conditions weighted equally; log
%   of the mean for linear power.
perCond = cell2mat(arrayfun(@(c) mean(M(cond == c, :), 1, 'omitnan'), conditions(:), 'UniformOutput', false));
if isPow, perCond = 10*log10(perCond); end
m = mean(perCond, 1, 'omitnan');
end

function U = circ_resample(x, W, xu)
%CIRC_RESAMPLE  Rows of W on the x axis (0..100, open ends) onto the uniform
%   circular grid xu, interpolating across the wrap.
U = nan(size(W, 1), numel(xu));
for i = 1:size(W, 1)
    w = W(i, :);
    xx = [x - 100, x, x + 100]; ww = [w, w, w];
    [xx, iu] = unique(round(xx, 6)); ww = ww(iu);         % x runs 0..100 inclusive, so 0 and 100 coincide
    U(i, :) = interp1(xx, ww, xu, 'linear');
end
end

function [a1, a2, ph2] = harmonics(U)
%HARMONICS  Amplitude of the first and second harmonic of each row (one row
%   is one period), and the phase of the second harmonic.
%   With c_k = (2/N) sum u(n) exp(-i 2 pi k n / N), the component is
%   |c_k| cos(2 pi k n/N + angle(c_k)); a positive phase difference means the
%   signal is EARLIER, so lag (in samples of the period) = -dphase/(2 pi k) N.
N = size(U, 2); n = 0:N-1;
c1 = (2/N) * (U * exp(-1i * 2*pi * 1 * n / N).');
c2 = (2/N) * (U * exp(-1i * 2*pi * 2 * n / N).');
a1 = abs(c1); a2 = abs(c2); ph2 = angle(c2);
end

function r = circ_xcorr(ref, sig, lags)
%CIRC_XCORR  r(lag) = corr(ref(n), sig(n + lag)) on a circular period.
r = nan(size(lags));
for i = 1:numel(lags)
    r(i) = corr(ref(:), circshift(sig(:), -lags(i)));
end
end

function s = sem(v)
v = v(isfinite(v)); s = std(v) / sqrt(numel(v));
end

function m = gmean(v)
m = mean(v(isfinite(v)));
end

function m = circ_mean(ph)
ph = ph(isfinite(ph)); m = angle(mean(exp(1i * ph)));
end

function s = circ_sem(ph)
ph = ph(isfinite(ph)); d = wrapToPi(ph - circ_mean(ph)); s = std(d) / sqrt(numel(d));
end

function [m, s] = circ_pct(pk)
%CIRC_PCT  Circular mean and s.e.m. of positions given in % of the cycle.
ph = pk(isfinite(pk)) / 100 * 2*pi;
m = mod(circ_mean(ph), 2*pi) / (2*pi) * 100;
s = circ_sem(ph) / (2*pi) * 100;
end

function y = wrapToPi(y)
y = mod(y + pi, 2*pi) - pi;
end

function s = phase_ranges(x, mask)
d = diff([0 mask(:).' 0]); st = find(d == 1); en = find(d == -1) - 1;
parts = arrayfun(@(a, b) sprintf('%.0f-%.0f%%', x(a), x(b)), st, en, 'UniformOutput', false);
s = strjoin(parts, ', ');
end

function print_coefs(say, m)
cn = m.CoefficientNames; est = m.Coefficients.Estimate; lo = m.Coefficients.Lower; hi = m.Coefficients.Upper; pv = m.Coefficients.pValue;
for i = 1:numel(cn)
    say('      %-14s %+.3f [%+.3f, %+.3f]  p = %.4f\n', cn{i}, est(i), lo(i), hi(i), pv(i));
end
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
if n < 3, return, end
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
    cc = bwconncomp(mask, 4); comps = cc.PixelIdxList;
    for k = 1:numel(comps)
        idx = comps{k};
        cl(end+1) = struct('idx', idx(:).', 'mass', sum(t(idx)), 'p', NaN); %#ok<AGROW>
    end
end
end

function s = cluster_text(S, ax1, ax2)
if isempty(S.clusters), s = sprintf('no cluster above threshold (n = %d)', S.n); return, end
[~, o] = sort([S.clusters.p]);
parts = {};
for k = o(1:min(3, numel(o)))
    c = S.clusters(k);
    [ip, il] = ind2sub(size(S.sig), c.idx);
    parts{end+1} = sprintf('phase %.0f-%.0f%%, lag %+.0f to %+.0f%%, mass %+.1f, p = %.4f', ...
        ax1(min(ip)), ax1(max(ip)), ax2(min(il)), ax2(max(il)), c.mass, c.p); %#ok<AGROW>
end
s = sprintf('smallest cluster p = %.4f; strongest: %s (n = %d)', S.minP, strjoin(parts, '; '), S.n);
end

function h = band_line(ax, x, M, col, lw)
ok = all(isfinite(M), 2);
m = mean(M(ok, :), 1); se = std(M(ok, :), 0, 1) / sqrt(sum(ok));
fill(ax, [x, fliplr(x)], [m - se, fliplr(m + se)], col, 'FaceAlpha', 0.2, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
h = plot(ax, x, m, '-', 'Color', col, 'LineWidth', lw);
end

function cyc_axes(ax, evX)
xline(ax, evX(2), '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
set(ax, 'XLim', [evX(1) evX(end)], 'XTick', evX, 'XTickLabel', {'FlxS', 'FlxE/ExtS', 'ExtE'}, 'Box', 'on');
end

function save_all(fig, outDir, name)
exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 200);
exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
fprintf('          %s\n', name);
end

function emit(fids, varargin)
for f = fids
    if f > 0, fprintf(f, varargin{:}); end
end
end

