%TRACKING_ERROR_WITHIN_TRIAL  How tracking error changes over the cycles of a trial.
%
%   Two figures from the warped tracking error of the coupling analysis (no EEG
%   needed beyond the cached epoch pairing, which is used only to restrict the
%   trials when USE_EEG_TRIALS_ONLY is true).
%
%     1  per participant, the cycles of each trial split into four quarters in
%        order (Q1 = first 25% of cycles). One dot per trial and quarter, its
%        mean error, coloured by pressure; black = mean +/- SD across trials;
%        dashed lines between quarters. First tile: the group, one grey line
%        per participant and the mean +/- s.e.m. across participants.
%     2  the same by cycle number within the trial (1, 2, 3, ...), as the excess
%        over each participant's plateau (mean of cycles 5 to 10), to show how
%        many cycles the start-up lasts.
%
%   Cycle mean error = mean absolute error over the warped cycle (deg). Epoch
%   numbers in the experiment stream start at 1 in every trial and have no
%   gaps, so the epoch number is the cycle's position in the trial.
%
%   Statistics printed: Q1 - Q4 per participant, paired t-test and Wilcoxon
%   signed-rank across participants, Friedman test over the four quarters.
%
%   Save in code/coupling/checks/, open, press Run.
%   Outputs in <repo>/figures/Figure5/qc/
%     tracking_error_quarters.{pdf,png}
%     tracking_error_by_cycle.{pdf,png}
%     tracking_error_within_trial_report.txt
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/coupling/checks/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('tracking_error_within_trial');
end
addpath(fullfile(fileparts(fileparts(fileparts(thisFile))), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);

%% Run-time choices
USE_EEG_TRIALS_ONLY = false;  % true: only trials that also have EEG epochs
DROP_ZERO_SCORE     = false;  % true: drop trials with a score of zero
N_CYCLE_PLOT        = 12;     % cycles shown in figure 2
PLATEAU_CYCLES      = 5:10;   % reference level for figure 2

outDir = fullfile(C.files.figureDir, 'qc');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
fid = fopen(fullfile(outDir, 'tracking_error_within_trial_report.txt'), 'w');
say = @(varargin) emit([1 fid], varargin{:});
if fid > 0, cleanupReport = onCleanup(@() fclose(fid)); end

%% Step 1. Load
fprintf('Step 1/4  Loading the warped tracking error ...\n');
in  = ensure_coupling_inputs(C, 'needPower', false, ...
    'rebuildPairing', false, 'rebuildError', false);
trk = in.trk;
nS  = numel(trk);
condCol = pressure_colours(cfg);

%% Step 2. Quarter means and cycle-number means per participant
fprintf('Step 2/4  Quarter and cycle-number means ...\n');
Q    = nan(nS, 4);                      % participant means per quarter
Rows = cell(nS, 1);                     % per trial: [trial pressure Q1..Q4]
Cyc  = nan(nS, N_CYCLE_PLOT);           % participant mean per cycle number
nCycAll = [];
for s = 1:nS
    t  = trk(s);
    te = t.trialEpoch;
    m  = mean(t.error, 2, 'omitnan');   % cycle mean error
    trials = unique(te(:, 1)).';
    if USE_EEG_TRIALS_ONLY
        iPair  = find([in.pairing.subject] == t.subject, 1);
        trials = intersect(trials, unique(in.pairing(iPair).pairs(:, 1)).');
    end
    rows = [];
    byCyc = cell(1, N_CYCLE_PLOT);
    for tr = trials
        k = find(te(:, 1) == tr);
        [~, o] = sort(te(k, 2));  k = k(o);
        if DROP_ZERO_SCORE && t.score(k(1)) == 0, continue, end
        n = numel(k);
        nCycAll(end+1) = n; %#ok<SAGROW>
        for j = 1:min(n, N_CYCLE_PLOT), byCyc{j}(end+1) = m(k(j)); end
        if n < 4, continue, end
        q = ceil(4 * (1:n) / n);
        rows(end+1, :) = [tr, t.pressure(k(1)), ...
            arrayfun(@(j) mean(m(k(q == j))), 1:4)]; %#ok<AGROW>
    end
    Rows{s} = rows;
    Q(s, :) = mean(rows(:, 3:6), 1);
    Cyc(s, :) = cellfun(@(v) mean_if(v, 10), byCyc);
    fprintf('          S%d: %d trials\n', t.subject, size(rows, 1));
end

%% Step 3. Statistics
fprintf('Step 3/4  Statistics ...\n');
d = Q(:, 1) - Q(:, 4);
[~, pT, ~, stT] = ttest(d);
pW = signrank(d);
pF = friedman(Q, 1, 'off');
say('Tracking error within trial, %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
say('EEG trials only: %d, drop score zero: %d\n', USE_EEG_TRIALS_ONLY, DROP_ZERO_SCORE);
say('Cycles per trial: median %g, range %d to %d\n\n', median(nCycAll), min(nCycAll), max(nCycAll));
say('%-8s %7s %7s %7s %7s %8s %7s\n', 'subject', 'Q1', 'Q2', 'Q3', 'Q4', 'Q1-Q4', 'trials');
for s = 1:nS
    say('S%-7d %7.2f %7.2f %7.2f %7.2f %+8.2f %7d\n', trk(s).subject, Q(s, :), d(s), size(Rows{s}, 1));
end
say('group    %7.2f %7.2f %7.2f %7.2f %+8.2f\n', mean(Q, 1), mean(d));
say('\nQ1 - Q4: t(%d) = %.2f, p = %.4g; Wilcoxon p = %.4g; positive in %d of %d\n', ...
    stT.df, stT.tstat, pT, pW, sum(d > 0), nS);
say('Friedman over Q1..Q4: p = %.4g\n\n', pF);
plateau = mean(Cyc(:, PLATEAU_CYCLES), 2, 'omitnan');
excess  = Cyc - plateau;
say('Excess over plateau (cycles %d-%d), by cycle number, group mean (deg):\n', ...
    PLATEAU_CYCLES(1), PLATEAU_CYCLES(end));
say('  %s\n', sprintf('%6d', 1:N_CYCLE_PLOT));
say('  %s\n', sprintf('%6.2f', mean(excess, 1, 'omitnan')));

%% Step 4. Figures
fprintf('Step 4/4  Drawing ...\n');
nCol = 4; nRow = ceil((nS + 2) / nCol);
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 40 9*nRow]);
tl  = tiledlayout(fig, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
rs  = RandStream('twister', 'Seed', 1);

ax = nexttile(tl); hold(ax, 'on');
plot(ax, 1:4, Q.', '-o', 'Color', [0.7 0.7 0.7], 'MarkerSize', 4, 'MarkerFaceColor', [0.7 0.7 0.7]);
errorbar(ax, 1:4, mean(Q, 1), std(Q, 0, 1) / sqrt(nS), '-o', 'Color', 'k', ...
    'LineWidth', 2.2, 'MarkerFaceColor', 'k', 'CapSize', 6);
dress(ax, sprintf('Group (n = %d), Q1-Q4 = %+.2f deg, p = %.3g', nS, mean(d), pT));

for s = 1:nS
    ax = nexttile(tl); hold(ax, 'on');
    R  = Rows{s};
    for j = 1:4
        xj = j + 0.56 * (rand(rs, size(R, 1), 1) - 0.5);
        for c = 1:numel(C.conditions)
            sel = R(:, 2) == C.conditions(c);
            scatter(ax, xj(sel), R(sel, 2 + j), 8, condCol(c, :), 'filled', ...
                'MarkerFaceAlpha', 0.55);
        end
    end
    mu = mean(R(:, 3:6), 1); sd = std(R(:, 3:6), 0, 1);     % SD across trials
    errorbar(ax, 1:4, mu, sd, '-o', 'Color', 'k', 'LineWidth', 1.8, ...
        'MarkerFaceColor', 'k', 'MarkerSize', 5, 'CapSize', 4);
    dress(ax, sprintf('S%d (%d trials)  Q1-Q4 = %+.2f deg', trk(s).subject, size(R, 1), d(s)));
end

ax = nexttile(tl); hold(ax, 'on'); axis(ax, 'off');
for c = 1:numel(C.conditions)
    scatter(ax, nan, nan, 30, condCol(c, :), 'filled', 'DisplayName', sprintf('%g bar', C.conditions(c)));
end
plot(ax, nan, nan, '-o', 'Color', 'k', 'MarkerFaceColor', 'k', ...
    'DisplayName', 'mean \pm SD across trials (group: \pm s.e.m.)');
legend(ax, 'Location', 'west', 'Box', 'off', 'FontSize', 10);
xlabel(tl, 'quarter of the trial''s cycles, in order (Q1 = first 25%)');
ylabel(tl, 'mean tracking error in that quarter (deg)');
title(tl, 'Tracking error across the cycles of a trial: one dot per trial and quarter', 'FontSize', 11);
save_fig(fig, outDir, 'tracking_error_quarters');

fig2 = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 16 11]);
ax = axes(fig2); hold(ax, 'on');
plot(ax, 1:N_CYCLE_PLOT, excess.', '-', 'Color', [0.75 0.75 0.75]);
ok = sum(isfinite(excess), 1);
errorbar(ax, 1:N_CYCLE_PLOT, mean(excess, 1, 'omitnan'), ...
    std(excess, 0, 1, 'omitnan') ./ sqrt(ok), '-o', 'Color', 'k', ...
    'LineWidth', 2, 'MarkerFaceColor', 'k');
yline(ax, 0, '--', 'Color', [0.5 0.5 0.5]);
xlabel(ax, 'cycle number within the trial');
ylabel(ax, sprintf('error minus plateau (cycles %d-%d), deg', PLATEAU_CYCLES(1), PLATEAU_CYCLES(end)));
title(ax, 'Start-up of tracking error within a trial', 'FontWeight', 'normal');
set(ax, 'Box', 'off', 'FontSize', 9); xticks(ax, 1:N_CYCLE_PLOT);
save_fig(fig2, outDir, 'tracking_error_by_cycle');
fprintf('Written to %s\n', outDir);


%% Local functions
function dress(ax, ttl)
for xv = [1.5 2.5 3.5]
    xline(ax, xv, '--', 'Color', [0.55 0.55 0.55], 'HandleVisibility', 'off');
end
xlim(ax, [0.5 4.5]); xticks(ax, 1:4); xticklabels(ax, {'Q1', 'Q2', 'Q3', 'Q4'});
title(ax, ttl, 'FontSize', 8, 'FontWeight', 'normal');
set(ax, 'FontSize', 8, 'Box', 'off');
end

function v = mean_if(x, nMin)
if numel(x) >= nMin, v = mean(x); else, v = NaN; end
end

function col = pressure_colours(cfg)
col = [0.30 0.61 0.84; 0.94 0.63 0.19; 0.75 0.22 0.17];
try
    c = double([cfg.colors.P1(:).'; cfg.colors.P3(:).'; cfg.colors.P6(:).']);
    if size(c, 2) == 3
        if max(c(:)) > 1, c = c / 255; end
        col = c;
    end
catch
end
end

function save_fig(fig, outDir, name)
exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 200);
end

function emit(fids, varargin)
for f = fids
    if f > 0, fprintf(f, varargin{:}); end
end
end
