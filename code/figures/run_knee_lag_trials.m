function run_knee_lag_trials()
%RUN_KNEE_LAG_TRIALS  Per-trial knee vs reference lag and RMS tracking error.
%
%   For every screened trial the kept flexion-to-flexion cycles are joined
%   in the order they were recorded into one knee-angle waveform and one
%   reference waveform. The best lag is the shift that maximizes the
%   normalized cross-correlation between the two. Two RMS tracking errors
%   are computed on the trial: with the reference as recorded (zero shift)
%   and with the reference shifted by the trial's best lag.
%
%   Sign convention: the knee is compared with reference(t - tau).
%   tau > 0 means the knee repeats the reference tau ms later, i.e. the knee
%   LAGS the reference. tau < 0 means the knee LEADS.
%
%   Trials  Screened trial table (behaviour_table.mat, 'intersection'
%           policy of screen_epochs). Within each trial the epochs kept are
%           those passing the tracking epoch flags of screen_epochs.
%   Joining Cycles share their boundary sample, so contiguous cycles join
%           seamlessly on the LSL time axis. A rejected cycle, or a
%           recording dropout, leaves a hole in time: grid points inside an
%           interval between two raw samples longer than GAP_X x the median
%           sample interval are marked invalid and are never used, neither
%           for the knee nor for the shifted reference. Nothing is spliced
%           across a hole.
%   Grid    The tracking stream is ~18 Hz, so both angles are interpolated
%           (pchip) onto a GRID_MS grid before the correlation.
%   RMS     True root-mean-square of knee - reference (deg). Both values
%           are computed on the same grid points: those where the knee,
%           the unshifted reference and the shifted reference are all valid.
%
%   Outputs <cfg.figures>/KneeLagTrials/
%           knee_lag_trials.csv, knee_lag_trials_report.txt,
%           knee_lag_trials_figure.{png,pdf}
%
%   Part of the KneeExo-EEG analysis code.

thisFile = mfilename('fullpath');
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
addpath(fileparts(thisFile));
cfg = kneeexo_config();

%% Settings
CONDS     = cfg.pressures;              % [1 3 6] bar
COND_NAME = cfg.conditionNames;         % Low, Medium, High
COLS      = [cfg.colors.P1; cfg.colors.P3; cfg.colors.P6];
GRID_MS   = 2;
TAU_MS    = -400:GRID_MS:400;
GAP_X     = 3;
outDir    = fullfile(cfg.figures, 'KneeLagTrials');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end

fprintf('Step 1: loading the screened trial table\n');
B = load(fullfile(cfg.masters, 'behaviour_table.mat'), 'T');
TT = B.T(:, {'SubjectID', 'RawTrial', 'Pressure'});
fprintf('  %d screened trials, %d participants\n', height(TT), numel(unique(TT.SubjectID)));
SUBJECTS = unique(TT.SubjectID).';

nAll = height(TT);
out = table(TT.SubjectID, TT.RawTrial, TT.Pressure, strings(nAll, 1), nan(nAll, 1), ...
    nan(nAll, 1), nan(nAll, 1), nan(nAll, 1), nan(nAll, 1), nan(nAll, 1), nan(nAll, 1), ...
    nan(nAll, 1), nan(nAll, 1), false(nAll, 1), ...
    'VariableNames', {'subject', 'trial', 'pressure_bar', 'demand', 'n_cycles', 'n_gaps', ...
    'duration_s', 'valid_s', 'lag_ms', 'peak_r', 'r_at_zero', 'rms_before_deg', ...
    'rms_after_deg', 'lag_at_search_edge'});
out.demand(:) = "";

fprintf('Step 2: joining cycles, cross-correlating and computing RMS per trial\n');
for sub = SUBJECTS
    L = load(fullfile(cfg.masters, sprintf('trk_master_sub-%d.mat', sub)), 'X', 'Enc', 'Ref', 'Tim');
    X = L.X;
    epOK = X.IsExperiment & X.EpochHasSignal & X.LengthsMatch & X.EventsValid & ...
        X.ScoreValid & ismember(X.Pressure, CONDS);
    rowsT = find(TT.SubjectID == sub).';
    nDone = 0;
    for ri = rowsT
        rows = find(X.RawTrial == TT.RawTrial(ri) & epOK);
        if isempty(rows), continue, end
        [~, o] = sort(X.RawEpoch(rows)); rows = rows(o);
        col = @(C) cell2mat(cellfun(@(v) double(v(:)), C(:), 'UniformOutput', false));
        t = col(L.Tim(rows)); e = col(L.Enc(rows)); r = col(L.Ref(rows));
        [t, iu] = unique(t, 'stable'); e = e(iu); r = r(iu);   % shared boundary samples once
        [t, o] = sort(t); e = e(o); r = r(o);
        if numel(t) < 20, continue, end

        tq = (t(1):GRID_MS/1000:t(end)).';
        eq = interp1(t, e, tq, 'pchip');
        rq = interp1(t, r, tq, 'pchip');
        dt = diff(t); gapI = find(dt > GAP_X * median(dt));
        ok = true(size(tq));
        for g = gapI.'
            ok(tq > t(g) & tq < t(g + 1)) = false;
        end

        % normalized cross-correlation over valid pairs, knee(t) vs ref(t - tau)
        Nq = numel(tq); idx = find(ok);
        rr = nan(numel(TAU_MS), 1);
        for j = 1:numel(TAU_MS)
            sh = round(TAU_MS(j) / GRID_MS);
            i2 = idx - sh;
            v = i2 >= 1 & i2 <= Nq; i1 = idx(v); i2 = i2(v);
            v = ok(i2); i1 = i1(v); i2 = i2(v);
            if numel(i1) < 100, continue, end
            a = eq(i1) - mean(eq(i1)); b = rq(i2) - mean(rq(i2));
            rr(j) = sum(a .* b) / sqrt(sum(a.^2) * sum(b.^2));
        end
        [lag, jmax] = refineMax(TAU_MS, rr);
        j0 = find(TAU_MS == 0);

        % RMS before and after shifting, on the same grid points
        rs = interp1(tq, rq, tq - lag / 1000, 'linear');
        okS = interp1(tq, double(ok), tq - lag / 1000, 'nearest') > 0;
        use = ok & okS & isfinite(rs);
        rmsBefore = sqrt(mean((eq(use) - rq(use)).^2));
        rmsAfter  = sqrt(mean((eq(use) - rs(use)).^2));

        c = find(CONDS == TT.Pressure(ri));
        out.demand(ri) = COND_NAME{c};
        out.n_cycles(ri) = numel(rows);
        out.n_gaps(ri) = numel(gapI);
        out.duration_s(ri) = t(end) - t(1);
        out.valid_s(ri) = sum(ok) * GRID_MS / 1000;
        out.lag_ms(ri) = lag;
        out.peak_r(ri) = rr(jmax);
        out.r_at_zero(ri) = rr(j0);
        out.rms_before_deg(ri) = rmsBefore;
        out.rms_after_deg(ri) = rmsAfter;
        out.lag_at_search_edge(ri) = jmax == 1 || jmax == numel(TAU_MS);
        nDone = nDone + 1;
    end
    s = out.subject == sub & isfinite(out.lag_ms);
    fprintf('  S%-2d %3d of %3d trials, lag median %+5.0f ms, RMS %.2f -> %.2f deg\n', sub, nDone, ...
        numel(rowsT), median(out.lag_ms(s)), median(out.rms_before_deg(s)), median(out.rms_after_deg(s)));
end

fprintf('Step 3: writing the per-trial CSV and the report\n');
writetable(out, fullfile(outDir, 'knee_lag_trials.csv'));
fid = fopen(fullfile(outDir, 'knee_lag_trials_report.txt'), 'w');
closer = onCleanup(@() fclose(fid));
say = @(varargin) emitBoth(fid, varargin{:});
say('Per-trial knee vs reference lag, written %s (MATLAB %s)\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version('-release'));
say('Lag = argmax of the normalized cross-correlation of knee(t) and reference(t - tau); tau > 0 = knee LAGS, tau < 0 = knee LEADS.\n');
say('Grid %d ms, search %d..%d ms, gap = raw interval > %d x median. RMS = true root-mean-square of knee - reference.\n\n', ...
    GRID_MS, TAU_MS(1), TAU_MS(end), GAP_X);
ok = isfinite(out.lag_ms);
say('Trials analysed %d of %d; lag at search edge %d; trials with at least one gap %d (median gaps per trial %d)\n', ...
    sum(ok), height(out), sum(out.lag_at_search_edge), sum(out.n_gaps > 0), median(out.n_gaps(ok)));
say('Cycles per trial median %d (range %d to %d); peak r median %.3f (min %.3f)\n\n', ...
    median(out.n_cycles(ok)), min(out.n_cycles(ok)), max(out.n_cycles(ok)), median(out.peak_r(ok)), min(out.peak_r(ok)));
say('%-4s %-7s %4s %22s %14s %14s %9s\n', 'Subj', 'Demand', 'n', 'lag ms mean (SD)', 'RMS before', 'RMS after', 'lead %');
for sub = SUBJECTS
    for c = 1:numel(CONDS)
        m = ok & out.subject == sub & out.pressure_bar == CONDS(c);
        say('S%-3d %-7s %4d %+10.1f (%5.1f) %8.2f (%4.2f) %8.2f (%4.2f) %8.0f\n', sub, COND_NAME{c}, sum(m), ...
            mean(out.lag_ms(m)), std(out.lag_ms(m)), mean(out.rms_before_deg(m)), std(out.rms_before_deg(m)), ...
            mean(out.rms_after_deg(m)), std(out.rms_after_deg(m)), 100 * mean(out.lag_ms(m) < 0));
    end
end
red = 100 * (1 - out.rms_after_deg(ok) ./ out.rms_before_deg(ok));
say('\nAll trials: lag %+.1f ms mean (SD %.1f), knee leads in %.0f %% of trials; RMS reduction by the shift %.1f %% median (IQR %.1f to %.1f)\n', ...
    mean(out.lag_ms(ok)), std(out.lag_ms(ok)), 100 * mean(out.lag_ms(ok) < 0), median(red), prctile(red, 25), prctile(red, 75));

fprintf('Step 4: drawing the per-participant figure\n');
drawFigure(out(ok, :), SUBJECTS, CONDS, COND_NAME, COLS, outDir);
fprintf('Done. Outputs in %s\n', outDir);
end


%% ===========================================================================
function drawFigure(D, SUBJECTS, CONDS, COND_NAME, COLS, outDir)
nS = numel(SUBJECTS); nCol = 2; nRow = ceil(nS / nCol);
fig = figure('Units', 'centimeters', 'Position', [1 1 18 3.6 * nRow + 1.2], 'Color', 'w', 'Visible', 'off');
tl = tiledlayout(fig, nRow, 2 * nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
fs = 6; rng(1);
jit = @(n) 0.13 * (2 * rand(n, 1) - 1);
lagLim = [min(D.lag_ms) max(D.lag_ms)] + [-10 10];
for si = 1:nS
    sub = SUBJECTS(si);
    % lag panel
    ax = nexttile(tl); hold(ax, 'on');
    for c = 1:numel(CONDS)
        m = D.subject == sub & D.pressure_bar == CONDS(c);
        y = D.lag_ms(m);
        scatter(ax, c + jit(numel(y)), y, 6, COLS(c, :), 'filled', 'MarkerFaceAlpha', 0.75);
        if numel(y) > 1
            errorbar(ax, c + 0.32, mean(y), std(y), 'k', 'LineWidth', 0.75, 'CapSize', 2);
            plot(ax, c + 0.32, mean(y), 'ko', 'MarkerSize', 2.5, 'MarkerFaceColor', 'k');
        end
    end
    yline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
    set(ax, 'XTick', 1:numel(CONDS), 'XTickLabel', COND_NAME, 'FontSize', fs, 'TickDir', 'out', 'Box', 'off');
    xlim(ax, [0.5 numel(CONDS) + 0.6]); ylim(ax, lagLim);
    ylabel(ax, 'Lag (ms)');
    title(ax, sprintf('S%d  lag', sub), 'FontSize', fs + 1, 'FontWeight', 'bold');

    % RMS panel: before (open) and after (filled), paired lines per trial
    ax = nexttile(tl); hold(ax, 'on');
    for c = 1:numel(CONDS)
        m = D.subject == sub & D.pressure_bar == CONDS(c);
        yb = D.rms_before_deg(m); ya = D.rms_after_deg(m); n = numel(yb);
        xb = c - 0.18 + 0.6 * jit(n); xa = xb + 0.36;
        plot(ax, [xb xa].', [yb ya].', '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.3);
        scatter(ax, xb, yb, 6, COLS(c, :), 'LineWidth', 0.5);
        scatter(ax, xa, ya, 6, COLS(c, :), 'filled', 'MarkerFaceAlpha', 0.75);
        if n > 1
            errorbar(ax, [c - 0.18 c + 0.18], [mean(yb) mean(ya)], [std(yb) std(ya)], 'k-', 'LineWidth', 0.75, 'CapSize', 2);
            plot(ax, c - 0.18, mean(yb), 'ko', 'MarkerSize', 2.5, 'MarkerFaceColor', 'w');
            plot(ax, c + 0.18, mean(ya), 'ko', 'MarkerSize', 2.5, 'MarkerFaceColor', 'k');
        end
    end
    set(ax, 'XTick', 1:numel(CONDS), 'XTickLabel', COND_NAME, 'FontSize', fs, 'TickDir', 'out', 'Box', 'off');
    xlim(ax, [0.5 numel(CONDS) + 0.5]);
    ylabel(ax, ['RMS error (' char(176) ')']);
    title(ax, sprintf('S%d  RMS error', sub), 'FontSize', fs + 1, 'FontWeight', 'bold');
end
title(tl, {'Per-trial knee vs reference lag and RMS tracking error', 'Dots = trials, black = mean \pm SD. Lag > 0: knee lags the reference. RMS: open = before shift, filled = after shift'}, 'FontSize', fs + 2);
exportgraphics(fig, fullfile(outDir, 'knee_lag_trials_figure.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(outDir, 'knee_lag_trials_figure.pdf'), 'ContentType', 'vector');
close(fig);
end

function [tau, j] = refineMax(TAU, y)
%REFINEMAX  Location of the maximum of y over TAU with parabolic refinement.
y = y(:).';
[~, j] = max(y);
tau = TAU(j);
if j > 1 && j < numel(TAU) && all(isfinite(y(j-1:j+1)))
    den = y(j-1) - 2 * y(j) + y(j+1);
    if den < 0, tau = TAU(j) + 0.5 * (y(j-1) - y(j+1)) / den * (TAU(2) - TAU(1)); end
end
end

function emitBoth(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end
