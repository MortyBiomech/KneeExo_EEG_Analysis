%RUN_FIGURES_SPEED_HARMONICS  Supplementary figure. Harmonic content and lag of
%   parieto-occipital power relative to knee speed (Figure 5).
%
%     a  Second-harmonic share, A(2F0) / (A(F0) + A(2F0)), of each
%        participant's mean cycle waveform for knee angle, knee speed,
%        tracking error, theta and alpha power, and the knee extensor and
%        flexor EMG envelopes. One point per participant, group mean +/-
%        s.e.m. across participants. A share near 1 means the waveform is
%        dominated by the twice-per-cycle component, near 0 by the once-per-
%        cycle component.
%     b  Lag of theta and alpha power behind knee speed, from the phase of the
%        second harmonic, in % of the movement cycle (positive = power later),
%        wrapped to +/-25 % (half the period of the second harmonic). One point
%        per participant, group mean +/- s.e.m.; one-sample t test against 0.
%
%   Data: <cfg.figures>/Figure5/figure5_results.mat, written by run_figure5.m
%   (fields H, the harmonics per signal and participant, and LagS, the lags).
%   Nothing is recomputed here, so the numbers are those of the Figure 5 stats
%   report. CLUSTER selects the cluster as in run_figure5.m.
%
%   Style follows run_figure_pam_force_angle.m and Figure 2; band colours
%   follow Figure 5 (theta purple, alpha green).
%
%   Outputs: <cfg.figures>/figureS_speed_harmonics[_<cluster>].{pdf,png}
%
%   Part of the KneeExo-EEG analysis code.

clear; clc;

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figureS_speed_harmonics.m');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);

%% Settings
CLUSTER = '';   % '' = left parieto-occipital (Figure5/); e.g. 'Right_Parieto_Occipital'
OUT_NAME = 'figureS_speed_harmonics';

S.font = 'Arial'; S.fsTick = 6; S.fsLab = 7; S.fsPanel = 8.2; S.lw = 0.5;
S.xLabelGapMM = 2; S.yLabelGapMM = 2;
colT = [0.29 0.25 0.63]; colA = [0.07 0.53 0.06]; colK = [0.45 0.45 0.45];
figW = 18.0; figH = 7.0;                     % cm
L.left = 1.30; L.bottom = 1.75; L.h = 4.40; L.wA = 9.80; L.gap = 1.80;
L.wB = 17.15 - L.left - L.wA - L.gap;
L.letterUp = 0.30;

%% Step 1. Load the Figure 5 results
fprintf('Step 1/3  Loading the Figure 5 results ...\n');
inDir = fullfile(cfg.figures, 'Figure5');
if ~isempty(CLUSTER)
    inDir = fullfile(inDir, CLUSTER);
    OUT_NAME = [OUT_NAME '_' CLUSTER];
end
R = load(fullfile(inDir, 'figure5_results.mat'), 'H', 'LagS');
fprintf('          %s\n', fullfile(inDir, 'figure5_results.mat'));

%% Step 2. Numbers
fprintf('Step 2/3  Second-harmonic shares and lags, group mean +/- s.e.m.\n');
sigs  = {'ang', 'spd', 'err', 'theta', 'alpha', 'emgExt', 'emgFlx'};
names = {'Knee angle', 'Knee speed', 'Tracking error', '\theta power', '\alpha power', ...
         'Extensor EMG', 'Flexor EMG'};
cols  = [colK; colK; colK; colT; colA; colK; colK];
share = cell(1, numel(sigs));
for g = 1:numel(sigs)
    v = R.H.(sigs{g}).share(:);
    share{g} = v;
    fprintf('          %-8s share %.3f +/- %.3f (n = %d)\n', sigs{g}, mean(v, 'omitnan'), ...
        sem(v), sum(isfinite(v)));
end
bands = {'theta', 'alpha'};
lag = cell(1, 2);
for b = 1:2
    v = R.LagS.(bands{b})(:);
    lag{b} = v;
    [~, pv, ~, st] = ttest(v);
    fprintf('          %-6s lag %+.1f +/- %.1f %% of cycle, t(%d) = %.2f, p = %.3f\n', ...
        bands{b}, mean(v, 'omitnan'), sem(v), st.df, st.tstat, pv);
end

%% Step 3. Draw
fprintf('Step 3/3  Drawing ...\n');
fig = figure('Units', 'centimeters', 'Position', [1 1 figW figH], 'Color', 'w', ...
    'PaperPositionMode', 'auto');
rng(7, 'twister');

% ---- a: second-harmonic share ----------------------------------------
axA = axes(fig, 'Units', 'centimeters', 'Position', [L.left L.bottom L.wA L.h]);
hold(axA, 'on');
plot(axA, [0.4 numel(sigs)+0.6], [0.5 0.5], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5, 'Tag', 'nc_frame');
for g = 1:numel(sigs)
    dots(axA, g, share{g}, cols(g, :));
end
set(axA, 'XLim', [0.4 numel(sigs)+0.6], 'XTick', 1:numel(sigs), 'XTickLabel', names, ...
    'YLim', [0 1], 'YTick', 0:0.25:1, 'FontName', S.font, 'FontSize', S.fsTick, ...
    'TickDir', 'in', 'Box', 'off', 'LineWidth', S.lw, 'TickLabelInterpreter', 'tex', ...
    'XTickLabelRotation', 30);
axisTitles(axA, '', 'Second-harmonic share', S);

% ---- b: lag behind knee speed ----------------------------------------
axB = axes(fig, 'Units', 'centimeters', 'Position', [L.left+L.wA+L.gap L.bottom L.wB L.h]);
hold(axB, 'on');
plot(axB, [0.4 2.6], [0 0], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.5, 'Tag', 'nc_frame');
dots(axB, 1, lag{1}, colT);
dots(axB, 2, lag{2}, colA);
set(axB, 'XLim', [0.4 2.6], 'XTick', 1:2, 'XTickLabel', {'\theta power', '\alpha power'}, ...
    'YLim', [-25 25], 'YTick', -20:10:20, 'FontName', S.font, 'FontSize', S.fsTick, ...
    'TickDir', 'in', 'Box', 'off', 'LineWidth', S.lw, 'TickLabelInterpreter', 'tex');
axisTitles(axB, '', 'Lag behind knee speed (% of cycle)', S);

% ---- panel letters ---------------------------------------------------
yLet = (L.bottom + L.h + L.letterUp) / figH;
letterAt(fig, (L.left - 1.10) / figW, yLet, 'a', S);
letterAt(fig, (L.left + L.wA + L.gap - 1.10) / figW, yLet, 'b', S);

if ~exist(cfg.figures, 'dir'), mkdir(cfg.figures); end
apply_nc_figure_style(fig);   % NC minimums: Arial, text >= 5 pt, lines >= 1 pt
exportgraphics(fig, fullfile(cfg.figures, [OUT_NAME '.pdf']), 'ContentType', 'vector', ...
    'BackgroundColor', 'white');
exportgraphics(fig, fullfile(cfg.figures, [OUT_NAME '.png']), 'Resolution', 600, ...
    'BackgroundColor', 'white');
fprintf('Written to %s\n', fullfile(cfg.figures, [OUT_NAME '.pdf']));

%% Local functions
function dots(ax, x, v, col)
% One point per participant, jittered, and the group mean +/- s.e.m. beside it.
    v = v(isfinite(v));
    jit = (rand(numel(v), 1) - 0.5) * 0.24;
    scatter(ax, x - 0.08 + jit, v, 12, 'MarkerFaceColor', col, 'MarkerFaceAlpha', 0.55, ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.5, 'Tag', 'nc_keep_linewidth');   % as Figure 2
    errorbar(ax, x + 0.24, mean(v), sem(v), 'k', 'LineWidth', 1.25, 'CapSize', 2.5, ...
        'Marker', 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
end

function s = sem(v)
    v = v(isfinite(v)); s = std(v) / sqrt(numel(v));
end

function axisTitles(ax, xStr, yStr, S)
% Axis titles at a fixed gap from the tick labels, as in run_figure_pam_force_angle.m.
    drawnow;
    pos = get(ax, 'Position');
    ti  = get(ax, 'TightInset');
    if ~isempty(xStr)
        yNorm = -(ti(2) + S.xLabelGapMM/10) / pos(4);
        text(ax, 0.5, yNorm, xStr, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontName', S.font, 'FontSize', S.fsLab, 'Clipping', 'off');
    end
    xNorm = -(ti(1) + S.yLabelGapMM/10) / pos(3);
    text(ax, xNorm, 0.5, yStr, 'Units', 'normalized', 'Rotation', 90, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontName', S.font, 'FontSize', S.fsLab, 'Clipping', 'off');
end

function letterAt(fig, x, y, letter, S)
% Panel letter in normalised figure units, bold, as in Figure 2.
    annotation(fig, 'textbox', [x y 0.03 0.03], 'String', letter, 'FontName', S.font, ...
        'FontSize', S.fsPanel, 'FontWeight', 'bold', 'EdgeColor', 'none', 'Margin', 0, ...
        'VerticalAlignment', 'bottom');
end
