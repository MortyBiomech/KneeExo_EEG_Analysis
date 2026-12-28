%RUN_FIGURE5_TIMELOCK_CYCLESHIFT  Mean of the per-participant peak r over
%   lags, tested against a null built by shifting single cycles.
%
%   Observed statistic
%     For each participant, the trial-first power waveform (theta or alpha)
%     against the participant's reference waveform (knee speed or tracking
%     error): maximum r over circular lags of +/-MAX_LAG_PCT of the cycle.
%     The statistic is the mean of these maxima across participants.
%   Null (single-cycle shifts)
%     In each of N_PERM permutations, every power cycle of every participant
%     is circularly shifted by its own random amount (uniform over the
%     cycle). The shifted cycles then go through exactly the same averaging
%     as the real data (cycles within trial, trials within condition, linear
%     power, dB per condition, conditions weighted equally, resampling to
%     100 points). The reference waveform is not touched. Each participant's
%     maximum r over the same lags is taken and the maxima are averaged.
%     The null keeps the number of cycles and the averaging, so it also
%     accounts for how closely a noisy average can resemble the reference by
%     chance. It asks whether power is phase-locked to the movement cycle
%     strongly enough to produce the observed peak r.
%     p one-sided = (1 + count of null >= observed) / (1 + N_PERM); Holm over
%     the 8 tests (2 clusters x 2 bands x 2 references).
%     Within a permutation the same cycle shifts are applied to theta and
%     alpha, and the shifted power is compared with both references; each
%     test's null is a valid permutation distribution, and Holm holds under
%     any dependence between tests.
%   Shift grid
%     The cycle axis has 135 samples; the first and last are the same phase
%     (circ_resample of run_figure5_timelock keeps the last), so a cycle is
%     shifted by an integer number of samples on the period of 134 samples
%     (0.75 % of the cycle per sample).
%
%   Inputs  data/derived/figure5_cycles_<cluster>.mat,
%           figure5_kinematics_<cluster>.mat,
%           <cfg.figures>/Figure5/timelock/timelock_results.mat (check only)
%   Outputs <cfg.figures>/Figure5/timelock/
%           timelock_cycleshift_report.txt, timelock_cycleshift.csv,
%           timelock_cycleshift_null.mat, timelock_cycleshift.png / .pdf
%   Set the environment variable KNEEEXO_NPERM for a shorter test run.
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figure5_timelock_cycleshift');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);

%% Settings
CLUSTERS    = {'Left_Parieto_Occipital', 'Right_Parieto_Occipital'};
BANDS       = {'theta', 'alpha'};
REFS        = {'spd', 'err'};
REF_LAB     = struct('spd', 'speed', 'err', 'error');
MAX_LAG_PCT = 25;
N_PERM      = 20000;
if ~isempty(getenv('KNEEEXO_NPERM')), N_PERM = str2double(getenv('KNEEEXO_NPERM')); end
RNG_SEED    = 2026;
BATCH       = 100;                     % permutations per vectorized batch
N_CHECK     = 50;                      % permutations checked against the direct method
xu   = 0:99;  nU = numel(xu);
lags = -MAX_LAG_PCT:MAX_LAG_PCT;
writeOut = N_PERM == 20000;

outDir = fullfile(cfg.figures, 'Figure5', 'timelock');
old = load(fullfile(outDir, 'timelock_results.mat'), 'R');
if writeOut
    fid = fopen(fullfile(outDir, 'timelock_cycleshift_report.txt'), 'w');
else
    fid = -1;
end
cleanupReport = onCleanup(@() close_if(fid));
say = @(varargin) emit([1 fid], varargin{:});
say('Figure 5 time-locking, mean of the per-participant peak r, single-cycle shift null, written %s (MATLAB %s)\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version('-release'));
say('Lag window +/-%d %%; %d permutations; seed %d. Every power cycle shifted by its own random amount, then averaged as the real data; reference untouched.\n', ...
    MAX_LAG_PCT, N_PERM, RNG_SEED);
say('p one-sided = (1 + count of null >= observed) / (1 + %d). Lags: positive = power later than the reference.\n\n', N_PERM);

res = struct('lab', {}, 'obs', {}, 'null', {}, 'p', {}, 'nP', {}, 'rmax', {}, 'lag', {});
for ci = 1:numel(CLUSTERS)
    cl = CLUSTERS{ci};
    rs = RandStream('twister', 'Seed', RNG_SEED);
    fprintf('Cluster %d/%d  %s: loading caches ...\n', ci, numel(CLUSTERS), cl);
    [D, K, x] = load_cluster(cfg, cl);
    nP = numel(D);
    M = resample_matrix(x, xu);                 % 135 x 100, linear as circ_resample
    nX = numel(x); per = nX - 1;                % period in samples (first = last phase)

    % per participant: cycle power, trial-first weights, reference lag matrices
    P = struct();
    for si = 1:nP
        V = [D(si).theta_lin, D(si).alpha_lin];   % nCyc x (2 * nX)
        P(si).V = V;
        P(si).W = trial_weights(D(si).cond, D(si).trial, C.conditions);
        P(si).nCyc = size(V, 1);
        P(si).Vf = [fft(V(:, 2:nX), [], 2), fft(V(:, nX + (2:nX)), [], 2)];   % DFT over the period, both bands
        f.spd = circ_resample(x, trial_first(K(si).spd, D(si).cond, D(si).trial, C.conditions, false), xu);
        f.err = circ_resample(x, trial_first(D(si).err, D(si).cond, D(si).trial, C.conditions, false), xu);
        for r = REFS
            P(si).F.(r{1}) = lag_matrix(f.(r{1}), lags);
        end
    end

    % observed (no shift), checked against the saved results
    obsR = struct();
    for si = 1:nP
        U = power_waveforms(P(si).V, P(si).W, M, nX);
        for bi = 1:2
            for r = REFS
                rr = zrow(U(bi, :)) * P(si).F.(r{1});
                [obsR.(BANDS{bi}).(r{1}).rmax(si, 1), j] = max(rr);
                obsR.(BANDS{bi}).(r{1}).lag(si, 1) = lags(j);
            end
        end
    end
    dMax = 0;
    for b = BANDS
        for r = REFS
            S = old.R.(cl).([b{1} '_' r{1}]);
            d = max(abs(obsR.(b{1}).(r{1}).rmax - S.rbest)); dMax = max(dMax, d);
            assert(d < 1e-6 && isequal(obsR.(b{1}).(r{1}).lag, S.lag), ...
                'Observed maxima differ from timelock_results.mat (%s %s %s, max diff %.3g)', cl, b{1}, r{1}, d);
        end
    end
    say('%s: observed per-participant maxima and lags match timelock_results.mat (max |difference| %.1e, rounding)\n', ...
        strrep(cl, '_', ' '), dMax);

    % null. Shifts are drawn in the order permutation, participant, cycle.
    fprintf('          drawing %d x %d participants of cycle shifts ...\n', N_PERM, nP);
    Ks = cell(1, nP);
    for si = 1:nP, Ks{si} = zeros(P(si).nCyc, N_PERM, 'uint8'); end
    for s = 1:N_PERM
        for si = 1:nP
            Ks{si}(:, s) = randi(rs, per, P(si).nCyc, 1) - 1;
        end
    end
    % fast exact form: a circular shift by k is a phase rotation of the DFT,
    % so the weighted sum of shifted cycles of a condition is
    % sum_k E(k, h) * (sum of the weighted DFTs of the cycles shifted by k).
    E = exp(-1i * 2*pi * (0:per-1).' * (0:per-1) / per);      % shift k x harmonic h
    E2 = reshape([E, E], per, 1, 2 * per);                    % both bands side by side
    acc = zeros(N_PERM, 4);
    tic
    for b0 = 1:BATCH:N_PERM
        bb = b0:min(b0 + BATCH - 1, N_PERM); nB = numel(bb);
        a = zeros(nB, 4);
        for si = 1:nP
            k = double(Ks{si}(:, bb));                        % nCyc x nB
            U = null_waveforms(P(si), k, E2, M, per);         % 2 bands x nB x 100
            t = 0;
            for bi = 1:2
                Z = squeeze(U(bi, :, :));
                if nB == 1, Z = Z(:).'; end
                Z = Z - mean(Z, 2); Z = Z ./ sqrt(sum(Z.^2, 2));
                for r = REFS
                    t = t + 1;
                    a(:, t) = a(:, t) + max(Z * P(si).F.(r{1}), [], 2);
                end
            end
        end
        acc(bb, :) = a / nP;
        if bb(end) == min(N_PERM, N_CHECK) || mod(bb(end), 2000) == 0
            el = toc;
            fprintf('          permutation %d/%d, %.0f s elapsed, about %.0f s left\n', bb(end), N_PERM, el, el / bb(end) * (N_PERM - bb(end)));
        end
    end
    % check: the first N_CHECK permutations again with the direct method
    % (shift every cycle, then the same averaging as the real data)
    nCk = min(N_PERM, N_CHECK); dChk = 0;
    for s = 1:nCk
        a = zeros(1, 4);
        for si = 1:nP
            Vs = shift_cycles(P(si).V, double(Ks{si}(:, s)), nX);
            U = power_waveforms(Vs, P(si).W, M, nX);
            t = 0;
            for bi = 1:2
                z = zrow(U(bi, :));
                for r = REFS
                    t = t + 1;
                    a(t) = a(t) + max(z * P(si).F.(r{1}));
                end
            end
        end
        dChk = max(dChk, max(abs(a / nP - acc(s, :))));
    end
    assert(dChk < 1e-5, 'Fast and direct null differ by %.3g', dChk);   % rounding, amplified because the shifted averages are nearly flat
    say('%s: null of the first %d permutations recomputed by shifting every cycle directly, max |difference| %.1e\n', ...
        strrep(cl, '_', ' '), nCk, dChk);
    t = 0;
    for b = BANDS
        for r = REFS
            t = t + 1;
            o = obsR.(b{1}).(r{1});
            res(end+1) = struct('lab', sprintf('%s PO, %s vs %s', cl(1), b{1}, REF_LAB.(r{1})), ...
                'obs', mean(o.rmax), 'null', acc(:, t), ...
                'p', (1 + sum(acc(:, t) >= mean(o.rmax))) / (N_PERM + 1), 'nP', nP, ...
                'rmax', o.rmax, 'lag', o.lag); %#ok<SAGROW>
        end
    end
end

%% Report and Holm
H = holm([res.p]);
say('%-24s %3s %22s %18s %24s %10s %10s\n', 'test', 'n', 'mean max r +/- s.e.m.', 'lag % +/- s.e.m.', ...
    'null mean (sd) [95th]', 'p', 'Holm');
for t = 1:numel(res)
    q = res(t);
    say('%-24s %3d %10.3f +/- %7.3f %+7.1f +/- %6.1f %8.3f (%5.3f) [%5.3f] %10.4g %10.4g\n', q.lab, q.nP, ...
        q.obs, sem(q.rmax), mean(q.lag), sem(q.lag), mean(q.null), std(q.null), quantile(q.null, 0.95), q.p, H(t));
end
say('Significant after Holm (alpha 0.05): %d of 8\n', sum(H < 0.05));
say('Smallest attainable p = %.3g\n', 1 / (N_PERM + 1));

if writeOut
    Tout = table({res.lab}.', [res.nP].', [res.obs].', arrayfun(@(q) sem(q.rmax), res).', ...
        arrayfun(@(q) mean(q.lag), res).', arrayfun(@(q) sem(q.lag), res).', ...
        arrayfun(@(q) mean(q.null), res).', arrayfun(@(q) std(q.null), res).', ...
        arrayfun(@(q) quantile(q.null, 0.95), res).', [res.p].', H, ...
        'VariableNames', {'test', 'n', 'mean_max_r', 'sem_max_r', 'mean_lag_pct', 'sem_lag_pct', ...
        'null_mean', 'null_sd', 'null_q95', 'p', 'p_holm'});
    writetable(Tout, fullfile(outDir, 'timelock_cycleshift.csv'));
    save(fullfile(outDir, 'timelock_cycleshift_null.mat'), 'res', 'H', 'lags', 'N_PERM', 'RNG_SEED', '-v7');

    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 30 13]);
    tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Mean of per-participant peak r (\\pm%d %% lags) vs single-cycle shift null, %d permutations', ...
        MAX_LAG_PCT, N_PERM), 'FontWeight', 'bold');
    for t = 1:numel(res)
        ax = nexttile(tl);
        q = res(t);
        histogram(ax, q.null, 60, 'FaceColor', [0.25 0.45 0.75], 'EdgeColor', 'none', 'Normalization', 'probability');
        hold(ax, 'on');
        xline(ax, q.obs, 'k-', 'LineWidth', 1.5);
        xline(ax, mean(q.null), 'k:');
        lo = min([q.null; q.obs]); hi = max([q.null; q.obs]); pad = 0.05 * (hi - lo);
        xlim(ax, [lo - pad, hi + pad]);
        text(ax, 0.02, 0.95, sprintf('obs %.3f\nnull %.3f\np = %.2g\nHolm = %.2g', q.obs, mean(q.null), q.p, H(t)), ...
            'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 7);
        title(ax, q.lab, 'FontWeight', 'normal', 'FontSize', 8);
        if t > 4, xlabel(ax, 'mean of per-participant max r'); end
        if mod(t, 4) == 1, ylabel(ax, 'proportion'); end
    end
    exportgraphics(fig, fullfile(outDir, 'timelock_cycleshift.png'), 'Resolution', 200);
    exportgraphics(fig, fullfile(outDir, 'timelock_cycleshift.pdf'), 'ContentType', 'vector');
    fprintf('Written to %s\n', outDir);
end


%% ===========================================================================
%  Local functions
%  ===========================================================================
function U = null_waveforms(Pi, k, E2, M, per)
%NULL_WAVEFORMS  Trial-first dB waveforms for a batch of permutations, with
%   every cycle shifted by k(cycle, permutation) samples. Exact: the shift is
%   applied as a phase rotation of each cycle's DFT. Returns 2 x nB x 100.
[nC, nB] = size(k);
nCond = size(Pi.W, 1);
[cnd, cyc, w] = find(Pi.W);                     % condition and weight of each cycle
row = ((0:nB-1) * nCond + cnd - 1) * per + k(cyc, :) + 1; % (cond, shift) row in each permutation
A = sparse(row(:), repmat(cyc, nB, 1), repmat(w, nB, 1), nB * nCond * per, nC);
G = full(A * Pi.Vf);                            % (shift, cond, perm) x (2 * per)
G = reshape(G, per, nCond * nB, 2 * per);
D = reshape(sum(G .* E2, 1), nCond * nB, 2 * per);
U = zeros(2, nB, size(M, 2));
for b = 1:2
    m = ifft(D(:, (b-1)*per + (1:per)), [], 2, 'symmetric');   % samples 2..nX
    m = [m(:, end), m];                         % sample 1 = sample nX
    u = 10*log10(m);
    u = reshape(mean(reshape(u, nCond, nB, []), 1), nB, []);
    U(b, :, :) = reshape(u * M, 1, nB, []);
end
end

function Vs = shift_cycles(V, k, nX)
%SHIFT_CYCLES  Circular shift of each cycle (row) by k samples on the period
%   of samples 2..nX (sample 1 is the same phase as sample nX), for each of
%   the bands stacked side by side in V.
nC = size(V, 1); per = nX - 1; nB = size(V, 2) / nX;
idx = mod((0:per-1) - k, per) + 2;              % nC x per, columns 2..nX
lin = (idx - 1) * nC + (1:nC).';
Vs = zeros(size(V));
for b = 1:nB
    off = (b - 1) * nX * nC;
    blk = V(lin + off);
    Vs(:, (b-1)*nX + (2:nX)) = blk;
    Vs(:, (b-1)*nX + 1) = blk(:, end);
end
end

function U = power_waveforms(V, W, M, nX)
%POWER_WAVEFORMS  Trial-first dB waveforms on the 100-point grid, one row per band.
nB = size(V, 2) / nX;
U = nan(nB, size(M, 2));
for b = 1:nB
    m = W * V(:, (b-1)*nX + (1:nX));             % conditions x nX, linear power
    U(b, :) = mean(10*log10(m), 1) * M;
end
end

function W = trial_weights(cond, trial, conds)
%TRIAL_WEIGHTS  Weights that give, per condition, the mean over trials of the
%   mean over the cycles of each trial (as trial_first, no missing values).
W = zeros(numel(conds), numel(cond));
for c = 1:numel(conds)
    inC = cond == conds(c);
    tr = unique(trial(inC));
    for t = 1:numel(tr)
        ii = inC & trial == tr(t);
        W(c, ii) = 1 / (sum(ii) * numel(tr));
    end
end
end

function F = lag_matrix(f, lags)
%LAG_MATRIX  Columns: the z-scored (unit-norm) reference shifted by each lag,
%   so that zrow(p) * F(:, L) = corr(circshift(p, -L), f).
f = f - mean(f); f = f / norm(f);
F = zeros(numel(f), numel(lags));
for j = 1:numel(lags)
    F(:, j) = circshift(f, lags(j)).';
end
end

function z = zrow(p)
z = p - mean(p); z = z / norm(z);
end

function M = resample_matrix(x, xu)
%RESAMPLE_MATRIX  circ_resample as a matrix (it is linear in the data).
n = numel(x); M = zeros(n, numel(xu));
for i = 1:n
    e = zeros(1, n); e(i) = 1;
    M(i, :) = circ_resample(x, e, xu);
end
end

function [D, K, x] = load_cluster(cfg, cl)
%LOAD_CLUSTER  As in run_figure5_timelock.
c = load(fullfile(cfg.derived, sprintf('figure5_cycles_%s.mat', cl)), 'D', 'axisInfo');
k = load(fullfile(cfg.derived, sprintf('figure5_kinematics_%s.mat', cl)), 'K');
D = c.D; K = k.K;
assert(isequal(arrayfun(@(d) d.subject, D), arrayfun(@(q) q.subject, K)), 'Participants differ between caches');
for si = 1:numel(D)
    keep = K(si).score > 0;
    D(si) = subset_rows(D(si), keep);
    K(si) = subset_rows(K(si), keep);
end
pct = c.axisInfo.pct;
x = (pct - pct(1)) / (pct(end) - pct(1)) * 100;
end

function w = trial_first(v, cond, trial, conds, isPow)
%TRIAL_FIRST  As in run_figure5_timelock.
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

function U = circ_resample(x, w, xu)
%CIRC_RESAMPLE  As in run_figure5_timelock.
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

function ph = holm(p)
[ps, o] = sort(p(:)); m = numel(ps);
adj = min(1, cummax((m - (1:m).' + 1) .* ps));
ph = nan(m, 1); ph(o) = adj;
end

function s = sem(v)
v = v(isfinite(v)); s = std(v) / sqrt(numel(v));
end

function close_if(fid)
if fid > 0, fclose(fid); end
end

function emit(fids, varargin)
for f = fids
    if f > 0, fprintf(f, varargin{:}); end
end
end
