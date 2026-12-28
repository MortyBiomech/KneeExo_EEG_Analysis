%RUN_FIGURES_STARTUP  Supplementary figure. Start-up of tracking error within a trial.
%
%   Tracking error of each cycle minus the participant's plateau (mean of
%   cycles 5 to 10), by cycle number within the trial. One grey line per
%   participant, group mean +/- s.e.m. across participants in black. This is
%   the evidence for excluding the first two cycles of each trial from the
%   Figure 5 analyses (run_figure5.m, SKIP_FIRST_CYCLES).
%
%   Trials of the familiarisation block (score 0) are excluded, as in
%   Figure 5. A cycle number enters a participant's curve only when at least
%   MIN_TRIALS trials reach it, so the long tail of a few long trials does not
%   carry the mean. Only cycle numbers reached by at least half of the
%   participants are drawn.
%
%   Data: the warped tracking error of the coupling analysis
%   (data/derived/tracking_error_warped.mat, from ensure_coupling_inputs).
%   Same computation as Figure 2 of
%   code/coupling/checks/tracking_error_within_trial.m, restyled.
%
%   Style follows run_figure_pam_force_angle.m and Figure 2: Arial, 6 pt
%   ticks, 7 pt labels, 0.5 pt axes, ticks inward, no box.
%
%   Outputs: <cfg.figures>/figureS_startup.{pdf,png}
%
%   Part of the KneeExo-EEG analysis code.

clear; clc;

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figureS_startup.m');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);

%% Settings
N_CYCLE_PLOT   = 12;      % cycle numbers shown
PLATEAU_CYCLES = 5:10;    % reference level
MIN_TRIALS     = 10;      % trials needed for a cycle number to enter a participant's curve
OUT_NAME       = 'figureS_startup';

S.font = 'Arial'; S.fsTick = 6; S.fsLab = 7; S.lw = 0.5;
S.xLabelGapMM = 2; S.yLabelGapMM = 2;
figW = 8.8; figH = 6.0;                  % cm, single column
L.left = 1.35; L.bottom = 1.05; L.w = 7.05; L.h = 4.65;

%% Step 1. Load
fprintf('Step 1/3  Loading the warped tracking error ...\n');
% The committed copy in data/derived holds all this figure needs, so it runs
% without the data release. Only a missing copy is built from the raw data.
if exist(C.files.error, 'file') == 2
    in = load(C.files.error, 'trk');
else
    in = ensure_coupling_inputs(C, 'needPower', false, ...
        'rebuildPairing', false, 'rebuildError', false);
end
trk = in.trk;
nS  = numel(trk);

%% Step 2. Cycle-number means per participant
fprintf('Step 2/3  Cycle-number means per participant (familiarisation trials excluded) ...\n');
Cyc = nan(nS, N_CYCLE_PLOT);
nTrialsUsed = zeros(nS, 1); nTrialsDropped = zeros(nS, 1);
for s = 1:nS
    t  = trk(s);
    te = t.trialEpoch;
    m  = mean(t.error, 2, 'omitnan');            % cycle mean absolute error, deg
    byCyc = cell(1, N_CYCLE_PLOT);
    for tr = unique(te(:, 1)).'
        k = find(te(:, 1) == tr);
        [~, o] = sort(te(k, 2)); k = k(o);
        if t.score(k(1)) == 0
            nTrialsDropped(s) = nTrialsDropped(s) + 1;
            continue
        end
        nTrialsUsed(s) = nTrialsUsed(s) + 1;
        for j = 1:min(numel(k), N_CYCLE_PLOT)
            byCyc{j}(end+1) = m(k(j));
        end
    end
    for j = 1:N_CYCLE_PLOT
        if numel(byCyc{j}) >= MIN_TRIALS, Cyc(s, j) = mean(byCyc{j}); end
    end
    fprintf('          S%-3d %4d trials used, %2d familiarisation trials dropped\n', ...
        t.subject, nTrialsUsed(s), nTrialsDropped(s));
end
plateau = mean(Cyc(:, PLATEAU_CYCLES), 2, 'omitnan');
excess  = Cyc - plateau;
nOk = sum(isfinite(excess), 1);
mE  = mean(excess, 1, 'omitnan');
sE  = std(excess, 0, 1, 'omitnan') ./ sqrt(nOk);
fprintf('          Excess over plateau (deg), group mean +/- s.e.m.:\n');
for j = 1:N_CYCLE_PLOT
    fprintf('            cycle %2d  %+5.2f +/- %4.2f  (n = %d)\n', j, mE(j), sE(j), nOk(j));
end
[~, p1] = ttest(excess(:, 1)); [~, p2] = ttest(excess(:, 2)); [~, p3] = ttest(excess(:, 3));
fprintf('          t-test vs 0: cycle 1 p = %.2g, cycle 2 p = %.2g, cycle 3 p = %.2g\n', p1, p2, p3);
% Shown: cycle numbers reached by at least half of the participants.
shown = 1:find(nOk >= ceil(nS/2), 1, 'last');
fprintf('          Shown: cycles 1 to %d (each reached by at least %d participants)\n', shown(end), ceil(nS/2));

%% Step 3. Draw
fprintf('Step 3/3  Drawing ...\n');
fig = figure('Units', 'centimeters', 'Position', [1 1 figW figH], 'Color', 'w', ...
    'PaperPositionMode', 'auto');
ax = axes(fig, 'Units', 'centimeters', 'Position', [L.left L.bottom L.w L.h]);
hold(ax, 'on');
plot(ax, [0.5 shown(end)+0.5], [0 0], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5, 'Tag', 'nc_frame');   % reference line, 0.5 pt as the frame
plot(ax, shown, excess(:, shown).', '-', 'Color', [0.65 0.65 0.65 0.6], 'LineWidth', 0.7, 'Tag', 'nc_keep_linewidth');   % participants, as Figure 2
errorbar(ax, shown, mE(shown), sE(shown), 'k-', 'LineWidth', 1.25, 'CapSize', 2.5, ...
    'Marker', 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
yMax = ceil(max(excess(:, shown), [], 'all', 'omitnan'));
yMin = floor(min(excess(:, shown), [], 'all', 'omitnan'));
set(ax, 'XLim', [0.5 shown(end)+0.5], 'XTick', shown, 'YLim', [yMin yMax], ...
    'YTick', yMin:yMax, 'FontName', S.font, 'FontSize', S.fsTick, 'TickDir', 'in', ...
    'Box', 'off', 'LineWidth', S.lw);
axisTitles(ax, 'Cycle within trial', ['Tracking error above plateau (' char(176) ')'], S);

if ~exist(cfg.figures, 'dir'), mkdir(cfg.figures); end
apply_nc_figure_style(fig);   % NC minimums: Arial, text >= 5 pt, lines >= 1 pt
exportgraphics(fig, fullfile(cfg.figures, [OUT_NAME '.pdf']), 'ContentType', 'vector', ...
    'BackgroundColor', 'white');
exportgraphics(fig, fullfile(cfg.figures, [OUT_NAME '.png']), 'Resolution', 600, ...
    'BackgroundColor', 'white');
fprintf('Written to %s\n', fullfile(cfg.figures, [OUT_NAME '.pdf']));

%% Local functions
function axisTitles(ax, xStr, yStr, S)
% Axis titles at a fixed gap from the tick labels, as in run_figure_pam_force_angle.m.
    drawnow;
    pos = get(ax, 'Position');
    ti  = get(ax, 'TightInset');
    xNorm = -(ti(1) + S.yLabelGapMM/10) / pos(3);
    yNorm = -(ti(2) + S.xLabelGapMM/10) / pos(4);
    text(ax, 0.5, yNorm, xStr, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', S.fsLab, 'Clipping', 'off');
    text(ax, xNorm, 0.5, yStr, 'Units', 'normalized', 'Rotation', 90, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontName', S.font, 'FontSize', S.fsLab, 'Clipping', 'off');
end
