%RUN_FIGURE5_BESTWORST_KINEMATICS  Kinematic control for the best versus worst
%   tracking cycles of Figure 5.
%
%   Question. Figure 5 compares, within each trial, the 25 % of cycles with
%   the lowest mean tracking error (best) with the 25 % with the highest
%   (worst). Tracking error differs by a factor of about three, power does
%   not. This script asks whether the two groups also differ in how the knee
%   actually moved, above all in knee speed, which would confound the
%   comparison.
%
%   Cycles, preprocessing and grouping are those of run_figure5.m, read from
%   the same caches and selected by the same code:
%     cycles   cycle-level EEG QC (ersp_params p.qc), first SKIP_FIRST_CYCLES
%              cycles of each trial excluded, cycles of familiarization trials
%              (score 0) excluded, time-warped cycle axis (flexion start,
%              flexion-to-extension reversal at 50 %, extension end).
%     groups   per condition and trial with at least MIN_CYCLES cycles, the
%              cycles are sorted by mean tracking error and the lowest and
%              highest floor(QUANT x n) taken (run_figure5, Step 2).
%     average  cycles within trial, trials within condition, then the three
%              conditions with equal weight: one best and one worst value
%              per participant. Participants are the units of inference.
%   Knee speed is |d(angle)/dt| of the encoder angle, warped to the cycle axis
%   (build_figure5_kinematics.m), as in Figure 5a.
%
%   Samples
%     left PO  the participants of the left parieto-occipital cluster (n = 13),
%              the sample of the EEG comparison.
%     all      every participant with Figure 5 kinematics (n = 14), the union
%              of the left and right parieto-occipital caches, as in
%              run_figure5_timelock (Step 4). For a participant in both caches
%              the left cache is used; the one participant only in the right
%              cache (S14) enters with the cycles that passed the QC of the
%              right cluster component.
%
%   Analyses
%     0  Reproduction check: the error, theta and alpha comparison of
%        run_figure5 (same seed, same test order) must give the numbers of
%        figure5_stats_report.txt.
%     1  Waveforms (knee speed, tracking error, knee angle): cluster-based
%        sign-flip permutation test across participants, as in run_figure5;
%        magnitude of the difference (mean and maximum absolute difference,
%        pointwise 95 % CI), and shape and timing (correlation of the best
%        and worst speed profiles, circular lag between them).
%     2  Scalars per cycle, averaged as above: cycle-mean knee speed, peak
%        knee speed in flexion and in extension, range of motion, peak and
%        minimum angle, phase of the two speed peaks, cycle duration,
%        cycle-mean target speed and cycle-mean error. Group means and s.e.m.,
%        paired difference with 95 % CI (t), percentage difference relative
%        to the best cycles, paired effect size d_z = mean/SD of the
%        differences, paired t test and Wilcoxon signed-rank test; Holm
%        correction over the four primary measures (mean speed, the two peak
%        speeds and range of motion).
%     3  Power predicted from the speed difference (left PO only): each
%        participant's slope of power on knee speed across the cycle
%        (trial-first waveforms of run_figure5_timelock), times their
%        difference in cycle-mean speed, against the observed difference in
%        cycle-mean power. A scale for the speed difference, not a test.
%
%   Outputs  <cfg.figures>/Figure5/bestworst_kinematics/
%     bestworst_kinematics_report.txt
%     bestworst_kinematics_participants.csv   one row per participant
%     bestworst_kinematics_results.mat
%     figureS_bestworst_kinematics.{pdf,png}       left PO sample (n = 13)
%     figureS_bestworst_kinematics_all.{pdf,png}   all participants (n = 14)
%     qc/bestworst_angle.{pdf,png}                 knee angle profiles
%
%   Statistics: cluster test as in run_figure5 (Maris and Oostenveld 2007,
%   J Neurosci Methods 164, 177-190, cited there from memory).
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figure5_bestworst_kinematics');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);
p = ersp_params();

%% Settings (selection settings identical to run_figure5)
CLUSTERS      = {'Left_Parieto_Occipital', 'Right_Parieto_Occipital'};   % first = EEG sample
QUANT         = 0.25;
MIN_CYCLES    = 4;
N_PERM        = 5000;
ALPHA_CLUSTER = 0.05;
RNG_SEED      = 2026;
MAX_SHIFT_PCT = 10;          % lag search between best and worst speed profiles
nCond         = numel(C.conditions);

outDir = fullfile(cfg.figures, 'Figure5', 'bestworst_kinematics');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
if exist(fullfile(outDir, 'qc'), 'dir') ~= 7, mkdir(fullfile(outDir, 'qc')); end
fid = fopen(fullfile(outDir, 'bestworst_kinematics_report.txt'), 'w');
cleanupReport = onCleanup(@() fclose(fid));
say = @(varargin) emit([1 fid], varargin{:});
say('Best versus worst tracking cycles: kinematic control, written %s (MATLAB %s)\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version('-release'));
say('Selection of run_figure5: worst and best %d%% of cycles by mean tracking error within trial (trials with >= %d cycles);\n', ...
    round(100*QUANT), MIN_CYCLES);
say('cycles averaged within trial, trials within condition, conditions weighted equally. %d sign flips, seed %d.\n\n', ...
    N_PERM, RNG_SEED);


%% ===========================================================================
%  Step 1. Caches and participants
%  ===========================================================================
fprintf('Step 1/6  Loading the Figure 5 caches ...\n');
Dall = {}; Kall = {}; src = {};
for ci = 1:numel(CLUSTERS)
    [D, K, x, xEdge] = load_cluster(cfg, CLUSTERS{ci});
    for si = 1:numel(D)
        if any(cellfun(@(d) d.subject == D(si).subject, Dall)), continue, end
        Dall{end+1} = D(si); Kall{end+1} = K(si); src{end+1} = CLUSTERS{ci}; %#ok<SAGROW>
    end
end
subj = cellfun(@(d) d.subject, Dall);
[subj, o] = sort(subj); Dall = Dall(o); Kall = Kall(o); src = src(o);
nP = numel(subj);
inLeft = strcmp(src, CLUSTERS{1});
nT = numel(x);
flex = x <= xEdge; ext = ~flex;
say('Participants %d (%s); left PO sample %d; taken from the right PO cache: %s\n', nP, ...
    sjoin(subj), sum(inLeft), sjoin(subj(~inLeft)));
say('Cycle axis %d points, flexion-to-extension reversal at %.1f %% of the 0-100 axis\n\n', nT, xEdge);


%% ===========================================================================
%  Step 2. Best and worst groups per participant
%  ===========================================================================
fprintf('Step 2/6  Selecting best and worst cycles and averaging ...\n');
WF   = {'spd', 'err', 'ang', 'tspd'};
SC   = {'mspd', 'pkF', 'pkE', 'rom', 'angMax', 'angMin', 'phPkF', 'phPkE', 'dur', 'mtspd', 'merr'};
scLab = struct('mspd', 'Cycle-mean knee speed (deg/s)', 'pkF', 'Peak knee speed, flexion (deg/s)', ...
    'pkE', 'Peak knee speed, extension (deg/s)', 'rom', 'Range of motion (deg)', ...
    'angMax', 'Peak flexion angle (deg)', 'angMin', 'Minimum angle (deg)', ...
    'phPkF', 'Phase of flexion speed peak (% cycle)', 'phPkE', 'Phase of extension speed peak (% cycle)', ...
    'dur', 'Cycle duration (ms)', 'mtspd', 'Cycle-mean target speed (deg/s)', 'merr', 'Cycle-mean tracking error (deg)');
for g = [WF, {'theta', 'alpha'}], B.(g{1}) = nan(nP, nT); Wo.(g{1}) = nan(nP, nT); end
for s = SC, Bs.(s{1}) = nan(nP, 1); Ws.(s{1}) = nan(nP, 1); end
nTr = zeros(nP, 1); nCb = zeros(nP, 1); nCw = zeros(nP, 1); nNaN = zeros(nP, 1);
for i = 1:nP
    d = Dall{i}; k = Kall{i};
    G = select_cycles(d, C.conditions, QUANT, MIN_CYCLES);
    nTr(i) = numel(G); nCb(i) = sum(arrayfun(@(q) numel(q.bot), G)); nCw(i) = sum(arrayfun(@(q) numel(q.top), G));
    sel = unique([vertcat(G.top); vertcat(G.bot)]);
    nNaN(i) = sum(any(~isfinite(k.spd(sel, :)), 2));
    V = struct('spd', k.spd, 'err', d.err, 'ang', k.ang, 'tspd', k.tspd);
    for g = WF
        [Wo.(g{1})(i, :), B.(g{1})(i, :)] = agg(V.(g{1}), G, nCond, false);
    end
    if inLeft(i)                      % power of the EEG cluster, for the reproduction check only
        for g = {'theta', 'alpha'}
            [Wo.(g{1})(i, :), B.(g{1})(i, :)] = agg(d.([g{1} '_lin']), G, nCond, true);
        end
    end
    % per-cycle scalars
    [pkF, iF] = max(k.spd(:, flex), [], 2); [pkE, iE] = max(k.spd(:, ext), [], 2);
    xF = x(flex); xE = x(ext);
    cyc = struct('mspd', mean(k.spd, 2), 'pkF', pkF, 'pkE', pkE, ...
        'rom', max(k.ang, [], 2) - min(k.ang, [], 2), 'angMax', max(k.ang, [], 2), ...
        'angMin', min(k.ang, [], 2), 'phPkF', xF(iF).', 'phPkE', xE(iE).', ...
        'dur', k.durationMs, 'mtspd', mean(k.tspd, 2), 'merr', mean(d.err, 2));
    for s = SC
        v = cyc.(s{1}); v(any(~isfinite(k.spd), 2)) = NaN;
        [Ws.(s{1})(i), Bs.(s{1})(i)] = agg(v, G, nCond, false);
    end
    fprintf('          S%-3d %3d trials ranked, %4d best and %4d worst cycles, %d with missing kinematics\n', ...
        subj(i), nTr(i), nCb(i), nCw(i), nNaN(i));
end
say('Trials ranked per participant %s\n', mat2str(nTr.'));
say('Cycles per group per participant (best = worst) %s\n', mat2str(nCb.'));
say('Selected cycles with missing kinematics: %d in total\n\n', sum(nNaN));


%% ===========================================================================
%  Step 3. Reproduction of run_figure5 (left PO)
%  ===========================================================================
fprintf('Step 3/6  Reproducing the Figure 5 comparison ...\n');
rs = RandStream('twister', 'Seed', RNG_SEED);   % run_figure5 order: err, theta, alpha
say('==== Reproduction of run_figure5, left PO (n = %d); expected err +6.000, p = 0.0004; theta +0.068, p = 0.3813; alpha +0.154, p = 0.0618\n', sum(inLeft));
for g = {'err', 'theta', 'alpha'}
    dA = Wo.(g{1})(inLeft, :) - B.(g{1})(inLeft, :);
    T0.(g{1}) = cluster_signflip(dA, N_PERM, ALPHA_CLUSTER, rs);
    say('  %-6s mean difference %+.3f; %s\n', g{1}, mean(dA(:)), cluster_text(T0.(g{1}), x));
end
say('\n');


%% ===========================================================================
%  Step 4. Statistics per sample
%  ===========================================================================
samples = struct('name', {'left PO', 'all'}, 'tag', {'leftPO', 'all'}, 'idx', {find(inLeft), 1:nP});
primary = {'mspd', 'pkF', 'pkE', 'rom'};
Res = struct();
for sm = 1:numel(samples)
    I = samples(sm).idx; n = numel(I);
    fprintf('Step 4/6  Statistics, %s sample (n = %d) ...\n', samples(sm).name, n);
    rs = RandStream('twister', 'Seed', RNG_SEED);
    say('==== %s sample, n = %d (%s)\n', samples(sm).name, n, sjoin(subj(I)));
    % ---- waveforms ------------------------------------------------------------
    say('-- Waveforms, worst minus best (cluster-based sign-flip test; magnitude across participants)\n');
    for g = {'err', 'spd', 'ang'}
        dA = Wo.(g{1})(I, :) - B.(g{1})(I, :);
        T = cluster_signflip(dA, N_PERM, ALPHA_CLUSTER, rs);
        m = mean(dA, 1); se = std(dA, 0, 1) / sqrt(n); tc = tinv(0.975, n - 1);
        refB = mean(mean(B.(g{1})(I, :), 2));
        [mx, imx] = max(abs(m));
        mad = mean(abs(dA), 2);                    % per participant mean |difference|
        W1 = struct('T', T, 'm', m, 'lo', m - tc*se, 'hi', m + tc*se, 'mad', mad);
        Res.(samples(sm).tag).wf.(g{1}) = W1;
        say('  %-4s %s\n', g{1}, cluster_text(T, x));
        say('       mean signed difference over the cycle %+.2f (%.1f%% of the best-cycle mean %.2f);\n', ...
            mean(m), 100*mean(m)/refB, refB);
        say('       largest group-mean difference %+.2f at %.0f%% of the cycle (95%% CI %+.2f to %+.2f; %.1f%% of the best-cycle mean);\n', ...
            m(imx), x(imx), W1.lo(imx), W1.hi(imx), 100*mx/refB);
        say('       per-participant mean |difference| %.2f +/- %.2f (%.1f%% of the best-cycle mean); pointwise 95%% CI spans %+.2f to %+.2f\n', ...
            mean(mad), std(mad)/sqrt(n), 100*mean(mad)/refB, min(W1.lo), max(W1.hi));
    end
    % shape and timing of the speed profiles
    xu = 0:99; Ub = circ_resample(x, B.spd(I, :), xu); Uw = circ_resample(x, Wo.spd(I, :), xu);
    lagsS = -MAX_SHIFT_PCT:MAX_SHIFT_PCT; r0 = nan(n, 1); lagB = nan(n, 1);
    for j = 1:n
        rr = arrayfun(@(L) corr_row(circshift(Uw(j, :), -L), Ub(j, :)), lagsS);
        r0(j) = rr(lagsS == 0); [~, jj] = max(rr); lagB(j) = lagsS(jj);
    end
    say('  Speed profile shape: r(best, worst) at zero lag %.4f (participants %.4f to %.4f)\n', mean(r0), min(r0), max(r0));
    say('  Lag of the worst behind the best speed profile %+.2f +/- %.2f %% of cycle (range %+d to %+d; %d of %d at 0); t p = %.3f\n', ...
        mean(lagB), std(lagB)/sqrt(n), min(lagB), max(lagB), sum(lagB == 0), n, ttest_p(lagB));
    Res.(samples(sm).tag).shape = struct('r0', r0, 'lag', lagB);
    % ---- scalars --------------------------------------------------------------
    say('-- Scalars (best, worst: mean +/- s.e.m.; difference = worst - best with 95%% CI; %% of best; d_z; p paired t / Wilcoxon)\n');
    say('  %-40s %18s %18s %26s %20s %7s %8s %8s %8s\n', 'measure', 'best', 'worst', 'difference (95% CI)', '% (95% CI)', 'd_z', 'p t', 'p Holm', 'p W');
    pp = nan(numel(SC), 1); S = struct();
    for q = 1:numel(SC)
        S.(SC{q}) = paired_stats(Bs.(SC{q})(I), Ws.(SC{q})(I));
        pp(q) = S.(SC{q}).p;
    end
    isPrim = ismember(SC, primary);
    ph = nan(numel(SC), 1); ph(isPrim) = holm(pp(isPrim));
    for q = 1:numel(SC)
        s = S.(SC{q}); s.pHolm = ph(q); S.(SC{q}) = s;
        say('  %-40s %8.2f +/- %6.2f %8.2f +/- %6.2f %+8.2f (%+7.2f to %+7.2f) %+6.1f (%+5.1f to %+5.1f) %+7.2f %8.4f %8s %8.4f\n', ...
            scLab.(SC{q}), s.mB, s.seB, s.mW, s.seW, s.md, s.ci(1), s.ci(2), s.pct, s.pctCI(1), s.pctCI(2), ...
            s.dz, s.p, num_or_dash(s.pHolm), s.pW);
    end
    say('  Holm correction over the primary measures (%s); the others are secondary, uncorrected.\n', strjoin(primary, ', '));
    Res.(samples(sm).tag).S = S;
    Res.(samples(sm).tag).idx = I;
    say('\n');
end


%% ===========================================================================
%  Step 5. Power predicted from the speed difference (left PO)
%  ===========================================================================
fprintf('Step 5/6  Power predicted from the speed difference ...\n');
TL = load(fullfile(cfg.figures, 'Figure5', 'timelock', 'timelock_results.mat'), 'R');
U = TL.R.Left_Parieto_Occipital.U; sTL = TL.R.Left_Parieto_Occipital.subjects(:).';
I = find(inLeft); assert(isequal(subj(I), sTL), 'Participants differ from the time-locking results');
dSpd = Ws.mspd(I) - Bs.mspd(I);
say('==== Power expected from the difference in cycle-mean knee speed (left PO, n = %d)\n', numel(I));
say('Slope of power on knee speed across the cycle, per participant (trial-first waveforms of run_figure5_timelock).\n');
say('Zero lag, and with power shifted by the participant''s best lag (upper bound of the coupling).\n');
pred = struct();
for b = {'theta', 'alpha'}
    obs = mean(Wo.(b{1})(I, :) - B.(b{1})(I, :), 2);
    lagI = TL.R.Left_Parieto_Occipital.([b{1} '_spd']).lag;
    sl0 = nan(numel(I), 1); slL = sl0;
    for j = 1:numel(I)
        c0 = polyfit(U.spd(j, :), U.(b{1})(j, :), 1); sl0(j) = c0(1);
        cL = polyfit(U.spd(j, :), circshift(U.(b{1})(j, :), -lagI(j)), 1); slL(j) = cL(1);
    end
    p0 = sl0 .* dSpd; pL = slL .* dSpd;
    pred.(b{1}) = struct('obs', obs, 'slope0', sl0, 'slopeLag', slL, 'pred0', p0, 'predLag', pL);
    s0 = paired_stats(zeros(size(obs)), obs);
    say('  %-6s slope %.4f +/- %.4f dB per deg/s (lag-aligned %.4f +/- %.4f); predicted difference %+.3f +/- %.3f dB (lag-aligned %+.3f +/- %.3f);\n', ...
        b{1}, mean(sl0), sem(sl0), mean(slL), sem(slL), mean(p0), sem(p0), mean(pL), sem(pL));
    say('         observed %+.3f dB (95%% CI %+.3f to %+.3f); r across participants, speed difference vs power difference %.2f (descriptive)\n', ...
        s0.md, s0.ci(1), s0.ci(2), corr(dSpd, obs));
    % Post hoc, descriptive: cycle-mean power by paired t (not the
    % pre-specified cluster test), and the window of the speed cluster.
    win = Res.leftPO.wf.spd.T.sig;
    if ~any(win), win = x <= 16; end
    oW = mean(Wo.(b{1})(I, win) - B.(b{1})(I, win), 2);
    pW = slL .* mean(Wo.spd(I, win) - B.spd(I, win), 2);
    sW = paired_stats(zeros(size(oW)), oW);
    say('         POST HOC: cycle-mean power, paired t p = %.4f, Wilcoxon p = %.4f, d_z = %.2f\n', s0.p, s0.pW, s0.dz);
    say('         POST HOC: %.0f-%.0f%% of the cycle (speed cluster), observed %+.3f dB (95%% CI %+.3f to %+.3f, p = %.4f), lag-aligned prediction from speed %+.3f +/- %.3f dB\n', ...
        min(x(win)), max(x(win)), sW.md, sW.ci(1), sW.ci(2), sW.p, mean(pW), sem(pW));
    pred.(b{1}).obsWin = oW; pred.(b{1}).predWin = pW;
end
say('\n');


%% ===========================================================================
%  Step 6. CSV, results and figures
%  ===========================================================================
fprintf('Step 6/6  Writing the CSV, results and figures ...\n');
Tcsv = table(subj(:), inLeft(:), string(src(:)), nTr, nCb, nCw, 'VariableNames', ...
    {'subject', 'in_left_PO', 'cycle_cache', 'trials_ranked', 'cycles_best', 'cycles_worst'});
for q = 1:numel(SC)
    Tcsv.([SC{q} '_best'])  = Bs.(SC{q});
    Tcsv.([SC{q} '_worst']) = Ws.(SC{q});
    Tcsv.([SC{q} '_diff'])  = Ws.(SC{q}) - Bs.(SC{q});
end
Tcsv.spd_mean_abs_diff = Res.all.wf.spd.mad;
Tcsv.spd_shape_r0 = Res.all.shape.r0;
Tcsv.spd_lag_worst_pct = Res.all.shape.lag;
for b = {'theta', 'alpha'}
    v = nan(nP, 1); v(I) = pred.(b{1}).obs; Tcsv.([b{1} '_diff_dB']) = v;
    v = nan(nP, 1); v(I) = pred.(b{1}).pred0; Tcsv.([b{1} '_pred_from_speed_dB']) = v;
end
writetable(Tcsv, fullfile(outDir, 'bestworst_kinematics_participants.csv'));
save(fullfile(outDir, 'bestworst_kinematics_results.mat'), 'B', 'Wo', 'Bs', 'Ws', 'Res', 'pred', ...
    'subj', 'inLeft', 'src', 'x', 'xEdge', 'T0', '-v7');

ST = figure_style(p);
for sm = 1:numel(samples)
    tag = samples(sm).tag; I = Res.(tag).idx;
    name = 'figureS_bestworst_kinematics'; if ~strcmp(tag, 'leftPO'), name = [name '_' tag]; end
    draw_figure(B, Wo, Bs, Ws, Res.(tag), I, x, xEdge, ST, p, outDir, name);
end
draw_angle_qc(B, Wo, Res, x, xEdge, ST, p, fullfile(outDir, 'qc'));
fprintf('Written to %s\n', outDir);


%% ===========================================================================
%  Local functions: selection and statistics
%  ===========================================================================
function [D, K, x, xEdge] = load_cluster(cfg, cl)
%LOAD_CLUSTER  Figure 5 caches, familiarization cycles removed (as run_figure5).
c = load(fullfile(cfg.derived, sprintf('figure5_cycles_%s.mat', cl)), 'D', 'axisInfo');
k = load(fullfile(cfg.derived, sprintf('figure5_kinematics_%s.mat', cl)), 'K');
D = c.D; K = k.K;
assert(isequal([D.subject], [K.subject]), 'Participants differ between caches');
for si = 1:numel(D)
    assert(size(D(si).err, 1) == size(K(si).ang, 1), 'Cycle counts differ, S%d', D(si).subject);
    keep = K(si).score > 0;
    D(si) = subset_rows(D(si), keep);
    K(si) = subset_rows(K(si), keep);
end
pct = c.axisInfo.pct;
x = (pct - pct(1)) / (pct(end) - pct(1)) * 100;
xEdge = (100*c.axisInfo.warpFrac - pct(1)) / (pct(end) - pct(1)) * 100;
end

function G = select_cycles(d, conds, QUANT, MIN_CYCLES)
%SELECT_CYCLES  The ranking of run_figure5 (Step 2, panel b), line for line.
G = struct('cond', {}, 'top', {}, 'bot', {});
for c = 1:numel(conds)
    inC = find(d.cond == conds(c));
    for u = unique(d.trial(inC)).'
        k = inC(d.trial(inC) == u);
        if numel(k) < MIN_CYCLES, continue, end
        [~, o] = sort(mean(d.err(k, :), 2));
        nq = max(1, floor(QUANT * numel(k)));
        G(end+1) = struct('cond', c, 'top', k(o(end-nq+1:end)), 'bot', k(o(1:nq))); %#ok<AGROW>
    end
end
end

function [mT, mB] = agg(V, G, nCond, isPow)
%AGG  Worst (top) and best (bot) cycles averaged within trial, then trials
%   within condition, then conditions with equal weight (run_figure5).
%   Power: linear means, dB per condition.
accT = []; accB = [];
for c = 1:nCond
    g = G([G.cond] == c);
    if isempty(g), continue, end
    cT = cell2mat(arrayfun(@(q) mean(V(q.top, :), 1, 'omitnan'), g(:), 'UniformOutput', false));
    cB = cell2mat(arrayfun(@(q) mean(V(q.bot, :), 1, 'omitnan'), g(:), 'UniformOutput', false));
    t = mean(cT, 1, 'omitnan'); b = mean(cB, 1, 'omitnan');
    if isPow, t = 10*log10(t); b = 10*log10(b); end
    accT(end+1, :) = t; accB(end+1, :) = b; %#ok<AGROW>
end
mT = mean(accT, 1); mB = mean(accB, 1);
end

function s = paired_stats(b, w)
b = b(:); w = w(:); ok = isfinite(b) & isfinite(w); b = b(ok); w = w(ok);
n = numel(b); d = w - b; tc = tinv(0.975, n - 1);
s.n = n; s.mB = mean(b); s.seB = std(b)/sqrt(n); s.mW = mean(w); s.seW = std(w)/sqrt(n);
s.md = mean(d); s.sed = std(d)/sqrt(n); s.ci = s.md + [-1 1]*tc*s.sed;
s.pct = 100*s.md/s.mB; s.pctCI = 100*s.ci/s.mB;
s.dz = s.md / std(d);
[~, s.p] = ttest(d);
if any(d ~= 0), s.pW = signrank(d); else, s.pW = 1; end
s.d = d;
end

function ph = holm(p)
[ps, o] = sort(p(:)); m = numel(ps);
adj = min(1, cummax((m - (1:m).' + 1) .* ps));
ph = nan(m, 1); ph(o) = adj;
end

function S = cluster_signflip(Zin, nPerm, alpha, rs)
% Copied from run_figure5.m, unchanged.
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
    cc = bwconncomp(mask, 4); comps = cc.PixelIdxList;
    for k = 1:numel(comps)
        idx = comps{k};
        cl(end+1) = struct('idx', idx(:).', 'mass', sum(t(idx)), 'p', NaN); %#ok<AGROW>
    end
end
end

function s = cluster_text(S, ax1)
if isempty(S.clusters), s = sprintf('no cluster above threshold (n = %d)', S.n); return, end
[~, o] = sort([S.clusters.p]);
parts = {};
for k = o(1:min(3, numel(o)))
    c = S.clusters(k);
    parts{end+1} = sprintf('%.0f-%.0f%%, mass %+.1f, p = %.4f', ax1(min(c.idx)), ax1(max(c.idx)), c.mass, c.p); %#ok<AGROW>
end
s = sprintf('smallest cluster p = %.4f; strongest: %s (n = %d)', S.minP, strjoin(parts, '; '), S.n);
end

function U = circ_resample(x, W, xu)
U = nan(size(W, 1), numel(xu));
for i = 1:size(W, 1)
    xx = [x - 100, x, x + 100]; ww = [W(i, :), W(i, :), W(i, :)];
    [xx, iu] = unique(round(xx, 6)); ww = ww(iu);
    U(i, :) = interp1(xx, ww, xu, 'linear');
end
end

function r = corr_row(a, b)
a = a - mean(a); b = b - mean(b);
r = sum(a .* b) / sqrt(sum(a.^2) * sum(b.^2));
end

function p = ttest_p(v)
if all(v == v(1)), p = 1; return, end
[~, p] = ttest(v);
end

function s = sem(v)
v = v(isfinite(v)); s = std(v) / sqrt(numel(v));
end

function s = num_or_dash(v)
if isnan(v), s = '-'; else, s = sprintf('%.4f', v); end
end

function s = sjoin(v)
s = strjoin(arrayfun(@(k) sprintf('S%d', k), v, 'UniformOutput', false), ' ');
if isempty(s), s = 'none'; end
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


%% ===========================================================================
%  Local functions: figure (style of run_figure5)
%  ===========================================================================
function draw_figure(B, Wo, Bs, Ws, R, I, x, xEdge, ST, p, outDir, name)
%DRAW_FIGURE  a knee speed, b tracking error (each with the worst - best
%   difference and its pointwise 95% CI below), c cycle-mean knee speed,
%   d peak knee speed in flexion and extension. Group mean +/- s.e.m.
%   across participants; thin grey lines join each participant's best and
%   worst values.
colWorst = [170 51 119]/255; colBest = [51 187 238]/255;
evX = [0, xEdge, 100];
L.W = 180;
L.yTick = 5; L.xTick = 3; L.labRow = 4;
L.yGap = p.plot.yLabelGapMM; L.xGap = p.plot.xLabelGapMM;
L.yl = L.yTick + L.yGap + L.labRow; L.xb = L.xTick + L.xGap + L.labRow;
L.evRow = 6; L.gap = 7; L.letter = 3.5;
% bottom row (c, d): paired plots; top row (a, b): waveform + difference strip
pB = L.xTick + 3; pH = 40; pTitle = 5;
dB = pB + pH + pTitle + 7 + L.xb; dH = 13; dGap = 2;
mB = dB + dH + dGap; mH = 46;
topEdge = mB + mH + L.evRow;
L.H = topEdge + 5;
aLeft = L.letter + L.yl; wfW = (L.W - 2 - aLeft - L.gap - L.yl) / 2;
bLeft = aLeft + wfW + L.gap + L.yl;
% bottom row spans the width of the top row: c under a, d (two plots) under b
dPairGap = 3; cW = wfW; dW = (wfW - dPairGap) / 2;
cLeft = aLeft; d1Left = bLeft; d2Left = d1Left + dW + dPairGap;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 L.W/10 L.H/10], ...
    'Renderer', p.plot.renderer);
n = numel(I);

% ---- a and b, waveforms -------------------------------------------------------
spec = {'spd', ['Knee speed (' char(176) ' s^{-1})'], ['Worst - best (' char(176) ' s^{-1})'], aLeft, 'a'; ...
        'err', ['Tracking error (' char(176) ')'], ['Worst - best (' char(176) ')'], bLeft, 'b'};
for r = 1:2
    g = spec{r, 1};
    ax = mm_axes(fig, L, spec{r, 4}, mB, wfW, mH);
    h = [band_line(ax, x, B.(g)(I, :), colBest), band_line(ax, x, Wo.(g)(I, :), colWorst)];
    yl = ylim(ax); ylim(ax, [-0.1 * yl(2), yl(2) * 1.2]);
    mark_sig(ax, x, R.wf.(g).T.sig);
    if ~any(R.wf.(g).T.sig)
        text(ax, 0.5, 0.04, 'No significant cluster', 'Units', 'normalized', 'FontName', ST.font, ...
            'FontSize', ST.tick, 'FontAngle', 'italic', 'Color', [0.35 0.35 0.35], ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    end
    style_cycle_axes(ax, evX, ST, false);
    place_label(ax, L, ST, 'y', spec{r, 2});
    draw_event_labels(ax, evX, ST, L.evRow, mH);
    lg = legend(ax, h([2 1]), {'Worst 25%', 'Best 25%'}, 'Location', 'northwest', 'Box', 'off', ...
        'FontName', ST.font, 'FontSize', ST.tick, 'AutoUpdate', 'off'); lg.ItemTokenSize = [14 6];
    mm_letter(fig, L, spec{r, 4} - L.yl - L.letter, topEdge - 5, spec{r, 5}, ST);
    % difference strip
    ax2 = mm_axes(fig, L, spec{r, 4}, dB, wfW, dH);
    w = R.wf.(g);
    fill(ax2, [x, fliplr(x)], [w.lo, fliplr(w.hi)], [0.5 0.5 0.5], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    yline(ax2, 0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', ST.axLW, 'Tag', 'nc_frame');
    plot(ax2, x, w.m, '-k', 'LineWidth', 1);
    lim = max(abs([w.lo, w.hi])) * 1.15; ylim(ax2, [-lim lim]);
    tk = nice_step(lim); set(ax2, 'YTick', [-tk 0 tk]);
    style_cycle_axes(ax2, evX, ST, true);
    place_label(ax2, L, ST, 'y', spec{r, 3});
    place_label(ax2, L, ST, 'x', p.plot.xLabel);
end

% ---- c and d, paired scalars ------------------------------------------------------
pspec = {'mspd', 'Cycle mean', 'c', cLeft, cW; 'pkF', 'Peak in flexion', 'd', d1Left, dW; ...
         'pkE', 'Peak in extension', '', d2Left, dW};
v = [Bs.mspd(I); Ws.mspd(I)]; ylC = [min(v) - 0.15*range(v), max(v) + 0.45*range(v)];
v = [Bs.pkF(I); Ws.pkF(I); Bs.pkE(I); Ws.pkE(I)]; ylD = [min(v) - 0.1*range(v), max(v) + 0.35*range(v)];
for q = 1:3
    f = pspec{q, 1}; left = pspec{q, 4};
    pW = pspec{q, 5};
    ax = mm_axes(fig, L, left, pB, pW, pH);
    b = Bs.(f)(I); w = Ws.(f)(I);
    for j = 1:n
        plot(ax, [1 2], [b(j) w(j)], '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 0.5, ...
            'Tag', 'nc_keep_linewidth');
    end
    scatter(ax, ones(n, 1), b, 8, colBest, 'filled');
    scatter(ax, 2*ones(n, 1), w, 8, colWorst, 'filled');
    errorbar(ax, 0.62, mean(b), std(b)/sqrt(n), 'o', 'Color', colBest, 'MarkerFaceColor', colBest, ...
        'MarkerSize', 3.5, 'LineWidth', 1, 'CapSize', 3);
    errorbar(ax, 2.38, mean(w), std(w)/sqrt(n), 'o', 'Color', colWorst, 'MarkerFaceColor', colWorst, ...
        'MarkerSize', 3.5, 'LineWidth', 1, 'CapSize', 3);
    if q == 1, ylim(ax, ylC); else, ylim(ax, ylD); end
    s = R.S.(f);
    text(ax, 0.5, 0.97, sprintf('%+.1f%% (95%% CI %+.1f to %+.1f)', s.pct, s.pctCI(1), s.pctCI(2)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontName', ST.font, 'FontSize', ST.tick);
    text(ax, 0.5, 0.88, sprintf('{\\itd}_z = %.2f, {\\itp} %s', s.dz, p_text(s.pHolm)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontName', ST.font, 'FontSize', ST.tick);
    set(ax, 'XLim', [0.3 2.7], 'XTick', [1 2], 'XTickLabel', {'Best', 'Worst'}, 'FontName', ST.font, ...
        'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'TickDir', 'in', 'Layer', 'top');
    text(ax, 0.5, 1 + 2.5/pH, pspec{q, 2}, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', 'FontName', ST.font, 'FontSize', ST.label);
    if q < 3, place_label(ax, L, ST, 'y', ['Knee speed (' char(176) ' s^{-1})']); else, set(ax, 'YTickLabel', []); end
    if ~isempty(pspec{q, 3})
        mm_letter(fig, L, left - L.yl - L.letter, pB + pH + pTitle - 4, pspec{q, 3}, ST);
    end
end
save_all(fig, outDir, name);
end

function draw_angle_qc(B, Wo, Res, x, xEdge, ST, p, outDir)
colWorst = [170 51 119]/255; colBest = [51 187 238]/255;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 7]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for tg = {'leftPO', 'all'}
    I = Res.(tg{1}).idx;
    ax = nexttile(tl); hold(ax, 'on');
    h = [band_line(ax, x, B.ang(I, :), colBest), band_line(ax, x, Wo.ang(I, :), colWorst)];
    mark_sig(ax, x, Res.(tg{1}).wf.ang.T.sig);
    xline(ax, xEdge, '--', 'Color', ST.evColor, 'Tag', 'nc_frame');
    set(ax, 'XLim', [0 100], 'XTick', [0 xEdge 100], 'XTickLabel', ST.cycleTicks, 'FontSize', 7, 'Box', 'on');
    s = Res.(tg{1}).S.rom;
    title(ax, sprintf('%s, n = %d; ROM worst - best %+.2f deg (%+.1f%%), p = %.3f', tg{1}, numel(I), ...
        s.md, s.pct, s.p), 'FontSize', 8, 'FontWeight', 'normal');
    xlabel(ax, p.plot.xLabel); ylabel(ax, 'Knee angle (deg, flexion positive)');
    legend(ax, h([2 1]), {'Worst 25%', 'Best 25%'}, 'Location', 'north', 'Box', 'off');
end
save_all(fig, outDir, 'bestworst_angle');
end

function s = p_text(pv)
if pv < 0.001, s = '< 0.001'; elseif pv < 0.01, s = sprintf('= %.3f', pv); else, s = sprintf('= %.2f', pv); end
end

function t = nice_step(lim)
c = [0.1 0.2 0.25 0.5 1 2 2.5 5 10 20 25 50];
t = c(find(c <= lim * 0.8, 1, 'last'));
if isempty(t), t = lim / 2; end
end

function ST = figure_style(p)
ST.font   = p.plot.fontName;          ST.tick  = p.plot.tickFontSize;
ST.label  = p.plot.labelFontSize;     ST.event = p.plot.eventFontSize;
ST.letter = p.plot.panelLabelFontSize; ST.letterWeight = p.plot.panelLabelFontWeight;
ST.axLW   = p.plot.axisLineWidth;     ST.evColor = p.plot.eventLineColor;
ST.evLW   = p.plot.eventLineWidth;    ST.evLabels = p.plot.eventLabels;
ST.evInsetMM = p.plot.eventLabelInsetMM;
ST.cycleTicks = p.plot.cycleTicks;    ST.fontSize = p.plot.fontSize;
end

function h = band_line(ax, x, M, col)
ok = all(isfinite(M), 2);
m = mean(M(ok, :), 1); se = std(M(ok, :), 0, 1) / sqrt(sum(ok));
fill(ax, [x, fliplr(x)], [m - se, fliplr(m + se)], col, 'FaceAlpha', 0.2, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
h = plot(ax, x, m, '-', 'Color', col, 'LineWidth', 1.5);
end

function mark_sig(ax, x, sig)
if ~any(sig), return, end
yl = ylim(ax); y = yl(1) + 0.04 * diff(yl);
d = diff([0 sig(:).' 0]); st = find(d == 1); en = find(d == -1) - 1;
for k = 1:numel(st)
    plot(ax, x([st(k) en(k)]), [y y], '-k', 'LineWidth', 1.8, 'HandleVisibility', 'off');
end
end

function place_label(ax, L, ST, side, str)
pos = ax.Position; wMM = pos(3) * L.W; hMM = pos(4) * L.H;
yOff = (L.yTick + L.yGap + L.labRow/2) / wMM;
xOff = (L.xTick + L.xGap + L.labRow/2) / hMM;
switch side
    case 'x',  xy = [0.5, -xOff];   rot = 0;
    case 'y',  xy = [-yOff, 0.5];   rot = 90;
end
text(ax, xy(1), xy(2), str, 'Units', 'normalized', 'Rotation', rot, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontName', ST.font, 'FontSize', ST.label, 'Color', 'k', 'Clipping', 'off');
end

function ax = mm_axes(fig, L, left, bottom, w, h)
ax = axes('Parent', fig, 'Units', 'normalized', 'Position', [left/L.W, bottom/L.H, w/L.W, h/L.H]);
hold(ax, 'on');
end

function style_cycle_axes(ax, evX, ST, showTickLabels)
xline(ax, evX(2), '--', 'Color', ST.evColor, 'LineWidth', ST.evLW, 'HandleVisibility', 'off', 'Tag', 'nc_frame');
set(ax, 'XLim', [evX(1) evX(end)], 'XTick', evX, 'FontName', ST.font, ...
    'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'Layer', 'top', 'TickDir', 'in');
if showTickLabels, set(ax, 'XTickLabel', ST.cycleTicks); else, set(ax, 'XTickLabel', []); end
end

function draw_event_labels(ax, evX, ST, rowMM, axHmm)
yNorm = 1 + (rowMM/2) / axHmm;
u = ax.Units; ax.Units = 'centimeters'; wMM = ax.Position(3) * 10; ax.Units = u;
for i = 1:numel(evX)
    xn = (evX(i) - evX(1)) / (evX(end) - evX(1));
    inset = ST.evInsetMM / wMM;
    if i == 1, xn = xn + inset; elseif i == numel(evX), xn = xn - inset; end
    xl = xlim(ax); yl = ylim(ax);
    text(ax, xl(1) + xn*diff(xl), yl(1) + yNorm*diff(yl), ST.evLabels{i}, 'Rotation', 90, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontName', ST.font, 'FontSize', ST.event, 'Clipping', 'off');
end
end

function mm_letter(fig, L, left, bottom, letter, ST)
annotation(fig, 'textbox', [left/L.W, bottom/L.H, 5/L.W, 5/L.H], 'String', letter, ...
    'FontName', ST.font, 'FontSize', ST.letter, 'FontWeight', ST.letterWeight, ...
    'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'bottom');
end

function save_all(fig, outDir, name)
apply_nc_figure_style(fig);   % NC minimums: Arial, text >= 5 pt, lines >= 1 pt
exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 600);
exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
fprintf('          %s\n', name);
end
