function run_knee_lag_group()
%RUN_KNEE_LAG_GROUP  Group figure of the per-trial knee vs reference lag.
%
%   Reads knee_lag_trials.csv (run_knee_lag_trials): one cross-correlation
%   lag and two RMS errors (reference as logged, reference shifted by the
%   trial's lag) per screened trial. Averages the trials per participant
%   and demand level, then draws one row: lag per participant by demand,
%   and RMS before vs after the shift per participant by demand.
%   Dots = participants, black = mean +/- s.e.m. across participants.
%   Lag > 0: knee lags the reference; lag < 0: knee leads.
%
%   Outputs <cfg.figures>/KneeLagTrials/
%           knee_lag_group_figure.{png,pdf}, knee_lag_group.csv,
%           knee_lag_group_report.txt
%
%   Part of the KneeExo-EEG analysis code.

thisFile = mfilename('fullpath');
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
addpath(fileparts(thisFile));
cfg = kneeexo_config();
CONDS = cfg.pressures; COND_NAME = cfg.conditionNames;
COLS = [cfg.colors.P1; cfg.colors.P3; cfg.colors.P6];
outDir = fullfile(cfg.figures, 'KneeLagTrials');

fprintf('Step 1: reading the per-trial results\n');
D = readtable(fullfile(outDir, 'knee_lag_trials.csv'));
D = D(isfinite(D.lag_ms), :);
SUB = unique(D.subject).'; nS = numel(SUB); nC = numel(CONDS);
fprintf('  %d trials, %d participants\n', height(D), nS);

fprintf('Step 2: averaging per participant and demand\n');
LAG = nan(nS, nC); RB = LAG; RA = LAG; NT = LAG;
for i = 1:nS
    for c = 1:nC
        m = D.subject == SUB(i) & D.pressure_bar == CONDS(c);
        NT(i, c) = sum(m);
        LAG(i, c) = mean(D.lag_ms(m)); RB(i, c) = mean(D.rms_before_deg(m)); RA(i, c) = mean(D.rms_after_deg(m));
    end
end
lagSub  = mean(LAG, 2);                                         % mean of the three demand means
lagSubT = arrayfun(@(s) mean(D.lag_ms(D.subject == s)), SUB(:)); % mean over all trials
sem = @(v) std(v) / sqrt(numel(v));

fid = fopen(fullfile(outDir, 'knee_lag_group_report.txt'), 'w');
closer = onCleanup(@() fclose(fid));
say = @(varargin) emitBoth(fid, varargin{:});
say('Group knee vs reference lag from per-trial cross-correlation, written %s (MATLAB %s)\n', ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), version('-release'));
say('Lag > 0 = knee lags, < 0 = knee leads. Trials averaged per participant and demand; mean +/- s.e.m. across n = %d participants.\n\n', nS);
say('Overall lag (mean of demand means)  %+.1f +/- %.1f ms; lead in %d of %d\n', mean(lagSub), sem(lagSub), sum(lagSub < 0), nS);
say('Overall lag (mean of all trials)    %+.1f +/- %.1f ms; lead in %d of %d\n\n', mean(lagSubT), sem(lagSubT), sum(lagSubT < 0), nS);
for c = 1:nC
    red = 100 * (1 - RA(:, c) ./ RB(:, c));
    [~, pr] = ttest(RB(:, c), RA(:, c));
    say('%-7s lag %+6.1f +/- %4.1f ms (lead in %2d of %d) | RMS before %.2f +/- %.2f, after %.2f +/- %.2f deg, reduction %.1f +/- %.1f %%, paired t p = %.2g\n', ...
        COND_NAME{c}, mean(LAG(:, c)), sem(LAG(:, c)), sum(LAG(:, c) < 0), nS, mean(RB(:, c)), sem(RB(:, c)), ...
        mean(RA(:, c)), sem(RA(:, c)), mean(red), sem(red), pr);
end
[pf, tbf] = friedman(LAG, 1, 'off');
say('\nDemand effect on lag: Friedman chi2(%d) = %.2f, p = %.3g\n', tbf{2, 3}, tbf{2, 5}, pf);
[pf2, tbf2] = friedman(RB - RA, 1, 'off');
say('Demand effect on the RMS reduction (deg): Friedman chi2(%d) = %.2f, p = %.3g\n', tbf2{2, 3}, tbf2{2, 5}, pf2);
say('\nPer participant (mean of demand means): %s\n', strjoin(arrayfun(@(s, v) sprintf('S%d %+.0f', s, v), SUB, lagSub.', 'UniformOutput', false), ', '));

G = table(repelem(SUB(:), nC), repmat(CONDS(:), nS, 1), reshape(NT.', [], 1), reshape(LAG.', [], 1), ...
    reshape(RB.', [], 1), reshape(RA.', [], 1), 'VariableNames', ...
    {'subject', 'pressure_bar', 'n_trials', 'lag_ms', 'rms_before_deg', 'rms_after_deg'});
writetable(G, fullfile(outDir, 'knee_lag_group.csv'));

fprintf('Step 3: drawing the one-row figure\n');
fig = figure('Units', 'centimeters', 'Position', [2 2 12 5.5], 'Color', 'w', 'Visible', 'off');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');
fs = 6; rng(2); jit = @(n) 0.12 * (2 * rand(n, 1) - 1);

ax = nexttile(tl); hold(ax, 'on');
for c = 1:nC
    scatter(ax, c + jit(nS), LAG(:, c), 12, COLS(c, :), 'filled', 'MarkerFaceAlpha', 0.8);
    errorbar(ax, c + 0.3, mean(LAG(:, c)), sem(LAG(:, c)), 'k', 'LineWidth', 1, 'CapSize', 3);
    plot(ax, c + 0.3, mean(LAG(:, c)), 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
end
yline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
set(ax, 'XTick', 1:nC, 'XTickLabel', COND_NAME); xlim(ax, [0.5 nC + 0.6]);
ylabel(ax, 'Knee lag (ms)'); xlabel(ax, 'Demand');
text(ax, 0.98, 0.98, 'knee lags \uparrow', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', fs);
text(ax, 0.98, 0.02, 'knee leads \downarrow', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', fs);
title(ax, 'a', 'Units', 'normalized', 'Position', [-0.2 1.02], 'FontWeight', 'bold');

ax = nexttile(tl); hold(ax, 'on');
for c = 1:nC
    xb = c - 0.17 + 0.5 * jit(nS); xa = xb + 0.34;
    plot(ax, [xb xa].', [RB(:, c) RA(:, c)].', '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.4);
    scatter(ax, xb, RB(:, c), 12, COLS(c, :), 'LineWidth', 0.75);
    scatter(ax, xa, RA(:, c), 12, COLS(c, :), 'filled', 'MarkerFaceAlpha', 0.8);
    errorbar(ax, [c - 0.17 c + 0.17], [mean(RB(:, c)) mean(RA(:, c))], [sem(RB(:, c)) sem(RA(:, c))], 'k-', 'LineWidth', 1, 'CapSize', 3);
    plot(ax, c - 0.17, mean(RB(:, c)), 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'w');
    plot(ax, c + 0.17, mean(RA(:, c)), 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
end
set(ax, 'XTick', 1:nC, 'XTickLabel', COND_NAME); xlim(ax, [0.5 nC + 0.5]); ylim(ax, [floor(min(RA(:))) ceil(max(RB(:))) + 1.5]);
ylabel(ax, ['RMS tracking error (' char(176) ')']); xlabel(ax, 'Demand');
hO = plot(ax, nan, nan, 'o', 'MarkerSize', 3.5, 'MarkerEdgeColor', [0.3 0.3 0.3], 'MarkerFaceColor', 'w');
hF = plot(ax, nan, nan, 'o', 'MarkerSize', 3.5, 'MarkerEdgeColor', [0.3 0.3 0.3], 'MarkerFaceColor', [0.3 0.3 0.3]);
lg = legend(ax, [hO hF], {'Logged reference', 'Shifted by trial lag'}, 'Location', 'north', ...
    'Orientation', 'horizontal', 'Box', 'off', 'FontSize', fs); lg.ItemTokenSize = [6 6];
title(ax, 'b', 'Units', 'normalized', 'Position', [-0.2 1.02], 'FontWeight', 'bold');

set(findall(fig, 'Type', 'axes'), 'FontSize', fs, 'TickDir', 'out', 'Box', 'off');
apply_nc_figure_style(fig);
exportgraphics(fig, fullfile(outDir, 'knee_lag_group_figure.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(outDir, 'knee_lag_group_figure.pdf'), 'ContentType', 'vector');
close(fig);
fprintf('Done. Outputs in %s\n', outDir);
end

function emitBoth(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end
