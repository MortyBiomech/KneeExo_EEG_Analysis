%RUN_FIGURE5_PAPER  Figure 5 of the paper and its two supplementary figures.
%
%   Figure 5, left parieto-occipital cluster
%     a  Knee speed (left axis) and theta and alpha power in dB (right axis)
%        across the movement cycle. Group mean +/- s.e.m.
%     b  Group-mean theta power against knee speed, at zero lag (pale) and
%        with theta at its group-average best lag. Filled = flexion half,
%        open = extension half, with the least-squares line.
%     c  As a, with tracking error in place of knee speed.
%     d  As b, against tracking error.
%     e  Peak correlation within +/-25 % lags per participant, the group
%        mean, the 95 % range of that mean when single cycles are shifted at
%        random, and the Holm-adjusted p.
%
%   figureS_speed_error
%     a  Knee speed and tracking error across the cycle.
%     b  Tracking error against knee speed at zero lag.
%
%   figureS_po_timelock
%     a  Per-participant zero-lag r of theta and alpha with knee speed and
%        tracking error, the group mean, its 95 % range under random phase
%        shifts, and the one-sided p, Holm-adjusted over the 8 zero-lag tests
%        of run_figure5_timelock (2 clusters x 2 bands x 2 references).
%     b  Per-participant theta lag behind knee speed and behind tracking
%        error, with the circular mean and its 95 % bootstrap interval.
%
%   Inputs. Committed copies are in data/derived/Figure5, so this script runs
%   on a fresh clone. Your own results in figures/Figure5 are used first:
%     run_figure5.m                     figures/Figure5/figure5_results.mat
%     run_figure5_timelock.m            figures/Figure5/timelock/timelock_results.mat
%     run_figure5_timelock_cycleshift.m figures/Figure5/timelock/timelock_cycleshift_null.mat
%   The waveforms are the trial-first waveforms of run_figure5_timelock.
%
%   Outputs, in figures/Figure5, each as pdf, png, eps and svg
%     figure5_paper, figureS_speed_error, figureS_po_timelock
%
%   Style follows Figures 3 and 4 (ersp_params p.plot).
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/figures/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('run_figure5_paper');
end
addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
p = ersp_params();

%% Settings
CLUSTER  = 'Left_Parieto_Occipital';
N_SHIFT  = 20000;            % null ranges of figureS_po_timelock (as run_figure5_timelock)
RNG_SEED = 2026;

figDir = fullfile(cfg.figures, 'Figure5');
if ~isfolder(figDir), mkdir(figDir); end
fprintf('Step 1/4  Loading results ...\n');
F5 = load(figure5_result_file(cfg, 'figure5_results.mat'), 'x', 'xEdge');
TL = load(figure5_result_file(cfg, 'timelock_results.mat'), 'R', 'xu', 'lags');
RC = TL.R.(CLUSTER);
U  = RC.U;
xu = [TL.xu, 100];                                  % close the cycle
wrapc = @(M) [M, M(:, 1)];
for s = {'spd', 'err', 'theta', 'alpha'}, U.(s{1}) = wrapc(U.(s{1})); end
evX = [0, F5.xEdge, 100];

ST = figure_style(p);
colS = [0.15 0.15 0.15]; colE = [0.80 0.40 0.05];
colT = [0.29 0.25 0.63]; colA = [0.07 0.53 0.06];

%% Figure 5
%   a  knee speed (left) and theta/alpha power (right)
%   b  group-mean theta against knee speed, theta at its group-average best lag
%   c  tracking error (left) and theta/alpha power (right)
%   d  group-mean theta against tracking error, theta at its group-average best lag
%   e  per-participant peak r within +/-25 % lags (left PO), group mean,
%      95 % range of the group mean under the single-cycle shift null,
%      Holm p (run_figure5_timelock_cycleshift.m, not rerun here)
fprintf('Step 2/4  Figure 5 ...\n');
CS = load(figure5_result_file(cfg, 'timelock_cycleshift_null.mat'), 'res', 'H');
L.W = 180;
L.yTick = 5; L.xTick = 3; L.labRow = 4;
L.yGap  = p.plot.yLabelGapMM; L.xGap = p.plot.xLabelGapMM;
L.yl = L.yTick + L.yGap + L.labRow; L.yt = L.yTick;
L.xb = L.xTick + L.xGap + L.labRow;
L.evRow = 6; L.gap = 6; L.right = 3; L.letter = 3.5;
axH1 = 32.5; axHe = axH1;                         % all three rows the same box height
legEY = 3.5;                                       % legend row of e
yE   = legEY + 4 + 9.5;                             % row 3 (e), room for two-line category labels
yC   = yE + axHe + 10 + L.xb;                       % row 2 (c, d)
legY = yC + axH1 + L.evRow + 8.8;                  % shared legend of rows 1 and 2
yTop = legY + 4.3 + L.xb;                          % row 1 (a, b)
letY = yTop + axH1 + L.evRow;
L.H  = ceil(letY + 4);
rightEdge = L.W - L.right;
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 L.W/10 L.H/10], ...
    'Renderer', p.plot.renderer);
wb = 46;
wa = rightEdge - L.letter - 3*L.yl - L.gap - wb;
aLeft = L.letter + L.yl; bLeft = aLeft + wa + L.yl + L.gap + L.yl;
pr = [inf -inf];
for b = {'theta', 'alpha'}
    m = mean(U.(b{1}), 1); se = std(U.(b{1}), 0, 1) / sqrt(size(U.(b{1}), 1));
    pr = [min(pr(1), min(m - se)), max(pr(2), max(m + se))];
end
powLimA = pr + [-0.08 0.08] * diff(pr);
powTickA = ceil(powLimA(1)/0.5)*0.5 : 0.5 : floor(powLimA(2)/0.5)*0.5;
flex = TL.xu < F5.xEdge;
G.spd = mean(RC.U.spd, 1); G.err = mean(RC.U.err, 1); G.theta = mean(RC.U.theta, 1);
pad = @(v) [min(v) max(v)] + [-0.08 0.08] * (max(v) - min(v));
refs  = {'spd', 'err'};
refY  = {[0 120], [0 10]};  refTick = {0:20:120, 0:2:10};
refLab = {['Knee speed (' char(176) ' s^{-1})'], ['Tracking error (' char(176) ')']};
rowY  = [yTop, yC]; lets = {'a', 'b'; 'c', 'd'};
for k = 1:2
    rf = refs{k};
    % ---- profile panel (a / c)
    ax = mm_axes(fig, L, aLeft, rowY(k), wa, axH1);
    yyaxis(ax, 'left');
    band_line(ax, xu, U.(rf), colRef(k, colS, colE), 1.5);
    ylim(ax, [0, 1.15 * max(mean(U.(rf), 1))]); set(ax, 'YTick', refTick{k});
    place_label(ax, L, ST, 'y', refLab{k});
    yyaxis(ax, 'right');
    band_line(ax, xu, U.theta, colT, 1.5);
    band_line(ax, xu, U.alpha, colA, 1.5);
    ylim(ax, powLimA); set(ax, 'YTick', powTickA);
    place_label(ax, L, ST, 'yr', 'Power (dB)');
    ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
    style_cycle_axes(ax, evX, ST, true);
    place_label(ax, L, ST, 'x', p.plot.xLabel);
    draw_event_labels(ax, evX, ST, L.evRow, axH1);
    mm_letter(fig, L, 0, rowY(k) + axH1 + L.evRow, lets{k, 1}, ST);
    % ---- loop panel (b / d): theta at the group-average best lag behind the reference
    lagD = RC.(['theta_' rf]).gaLag;
    gx = G.(rf); gy = circshift(G.theta, -lagD); col = colT;
    ax = mm_axes(fig, L, bLeft, rowY(k), wb, axH1);
    colZ = 0.35 * col + 0.65 * [1 1 1];                % faded theta colour for the zero-lag loop
    gz = G.theta;
    plot(ax, [gx gx(1)], [gz gz(1)], '-', 'Color', colZ, 'LineWidth', 0.6);
    plot(ax, gx(flex), gz(flex), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', colZ, 'MarkerEdgeColor', colZ, 'LineWidth', 0.5);
    plot(ax, gx(~flex), gz(~flex), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', colZ, 'LineWidth', 0.5);
    cz = polyfit(gx, gz, 1); xl = [min(gx) max(gx)];
    plot(ax, xl, polyval(cz, xl), '--', 'Color', colZ, 'LineWidth', 1);
    plot(ax, [gx gx(1)], [gy gy(1)], '-', 'Color', [col 0.5], 'LineWidth', 0.6);
    plot(ax, gx(flex), gy(flex), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', col, 'MarkerEdgeColor', col, 'LineWidth', 0.5);
    plot(ax, gx(~flex), gy(~flex), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', col, 'LineWidth', 0.5);
    cf = polyfit(gx, gy, 1); xl = [min(gx) max(gx)];
    plot(ax, xl, polyval(cf, xl), '-k', 'LineWidth', 1);
    r0 = corr(G.(rf)(:), G.theta(:)); rL = corr(gx(:), gy(:));
    lines = {sprintf('\\color[rgb]{%.3f %.3f %.3f}Theta %d%% later: r = %.2f', col, lagD, rL), ...
             sprintf('\\color[rgb]{%.3f %.3f %.3f}Zero lag: r = %.2f', colZ, r0)};
    text(ax, 0.05, 0.95, lines, 'Interpreter', 'tex', ...
        'Units', 'normalized', 'FontName', ST.font, 'FontSize', ST.tick, 'VerticalAlignment', 'top');
    set(ax, 'FontName', ST.font, 'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'Layer', 'top', 'TickDir', 'in');
    xlim(ax, pad(gx)); ylim(ax, powLimA); set(ax, 'YTick', powTickA);
    plot(ax, gx(1), gy(1), 's', 'MarkerSize', 4.5, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
    place_label(ax, L, ST, 'x', refLab{k});
    place_label(ax, L, ST, 'y', 'Theta power (dB)');
    mm_letter(fig, L, bLeft - L.yl - L.letter, rowY(k) + axH1 + L.evRow, lets{k, 2}, ST);
    fprintf('          group-average theta vs %s: r %.3f at zero lag, %.3f at +%d %%\n', rf, r0, rL, lagD);
end
legend_row_mm(fig, L, legY, {
    {'line', colS, '-'}, 'Knee speed'; {'line', colE, '-'}, 'Tracking error';
    {'line', colT, '-'}, 'Theta power'; {'line', colA, '-'}, 'Alpha power';
    {'marker', 'o', [0.3 0.3 0.3], [0.3 0.3 0.3], 2.5}, 'Flexion'; {'marker', 'o', 'w', [0.3 0.3 0.3], 2.5}, 'Extension';
    {'marker', 's', 'k', 'w', 4.5}, 'Flexion start'}, 4, ST);

% ---- e: per-participant peak r within +/-25 % lags, left PO --------------------
labs = {'L PO, theta vs speed', 'L PO, theta vs error', 'L PO, alpha vs speed', 'L PO, alpha vs error'};
grpCol = {colT, colT, colA, colA}; grpFill = [true false true false];
xNames = {'Theta\newlinevs speed', 'Theta\newlinevs error', 'Alpha\newlinevs speed', 'Alpha\newlinevs error'};
we = rightEdge - aLeft;
ax = mm_axes(fig, L, aLeft, yE, we, axHe);
allR = [];
for g = 1:4
    k = find(strcmp({CS.res.lab}, labs{g}));
    rr = CS.res(k); v = rr.rmax(:); allR = [allR; v]; %#ok<AGROW>
    q = quantile(rr.null, [0.025 0.975]);
    patch(ax, g + [-0.32 0.32 0.32 -0.32], q([1 1 2 2]), [0.85 0.85 0.85], 'EdgeColor', 'none');
    n = numel(v); jx = 0.16 * sin((1:n) * 2.39996);   % fixed, non-random horizontal spread
    if grpFill(g), fc = grpCol{g}; else, fc = 'w'; end
    plot(ax, g + jx(1:n), v, 'o', 'MarkerSize', 3.2, 'MarkerFaceColor', fc, 'MarkerEdgeColor', grpCol{g}, 'LineWidth', 0.8);
    plot(ax, g + [-0.3 0.3], [1 1] * mean(v), '-k', 'LineWidth', 2);
    text(ax, g, 1.16, sprintf('\\itp\\rm_{Holm} %s', fmt_p(CS.H(k))), 'HorizontalAlignment', 'center', ...
        'FontName', ST.font, 'FontSize', ST.tick, 'VerticalAlignment', 'middle');
    fprintf('          e: %s mean %.3f, null 95%% range %.3f to %.3f, Holm p %.4f\n', labs{g}, mean(v), q, CS.H(k));
end
xlim(ax, [0.45 4.55]); ylim(ax, [floor(min(allR) * 10) / 10 - 0.05, 1.32]);
set(ax, 'XTick', 1:4, 'XTickLabel', xNames, 'TickLabelInterpreter', 'tex', 'YTick', -0.5:0.25:1, ...
    'FontName', ST.font, 'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'Layer', 'top', 'TickDir', 'in');
place_label(ax, L, ST, 'y', 'Peak correlation (r)');
mm_letter(fig, L, 0, yE + axHe + 3, 'e', ST);
legend_row_mm(fig, L, legEY, {
    {'marker', 'o', [0.3 0.3 0.3], [0.3 0.3 0.3], 3.2}, 'One participant, vs speed';
    {'marker', 'o', 'w', [0.3 0.3 0.3], 3.2}, 'One participant, vs error';
    {'line', 'k', '-'}, 'Group mean';
    {'patch', [0.85 0.85 0.85]}, '95% range of the mean under random cycle shifts'}, 4, ST);
% ---- same physical tick length in every panel (MATLAB scales TickLength by the longer side)
tickMM = 0.01 * wa;                                % the length panels a and c already have
for axk = findall(fig, 'Type', 'axes')'
    if strcmp(axk.Visible, 'off'), continue; end
    pz = axk.Position .* [L.W L.H L.W L.H];
    axk.TickLength = [tickMM / max(pz(3), pz(4)), 0.025];
end
fprintf('          figure size %.0f x %.0f mm\n', L.W, L.H);
save_all(fig, figDir, 'figure5_paper', {'pdf', 'png', 'eps', 'svg'});

%% Supplementary figure: knee speed and tracking error (figureS_speed_error)
fprintf('Step 3/4  Supplementary speed-error figure ...\n');
LS = L; axHs = 36;
legS = 4; yS = legS + 4.3 + L.xb; letS = yS + axHs + L.evRow; LS.H = ceil(letS + 4);
figS = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 LS.W/10 LS.H/10], 'Renderer', p.plot.renderer);
ax = mm_axes(figS, LS, aLeft, yS, wa, axHs);
yyaxis(ax, 'left');
band_line(ax, xu, U.spd, colS, 1.5);
ylim(ax, [0 120]); set(ax, 'YTick', 0:20:120);
place_label(ax, LS, ST, 'y', refLab{1});
yyaxis(ax, 'right');
band_line(ax, xu, U.err, colE, 1.5);
ylim(ax, [0 10]); set(ax, 'YTick', 0:2:10);
place_label(ax, LS, ST, 'yr', refLab{2});
ax.YAxis(1).Color = 'k'; ax.YAxis(2).Color = 'k';
style_cycle_axes(ax, evX, ST, true);
place_label(ax, LS, ST, 'x', p.plot.xLabel);
draw_event_labels(ax, evX, ST, LS.evRow, axHs);
mm_letter(figS, LS, 0, letS, 'a', ST);
gx = G.spd; gy = G.err; col = colE;
ax = mm_axes(figS, LS, bLeft, yS, wb, axHs);
plot(ax, [gx gx(1)], [gy gy(1)], '-', 'Color', [col 0.5], 'LineWidth', 0.6);
plot(ax, gx(flex), gy(flex), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', col, 'MarkerEdgeColor', col, 'LineWidth', 0.5);
plot(ax, gx(~flex), gy(~flex), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', col, 'LineWidth', 0.5);
cf = polyfit(gx, gy, 1); xl = [min(gx) max(gx)];
plot(ax, xl, polyval(cf, xl), '-k', 'LineWidth', 1);
rE = corr(gx(:), gy(:));
text(ax, 0.05, 0.95, {'Zero lag', sprintf('r = %.2f', rE)}, 'Units', 'normalized', ...
    'FontName', ST.font, 'FontSize', ST.tick, 'VerticalAlignment', 'top');
set(ax, 'FontName', ST.font, 'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'Layer', 'top', 'TickDir', 'in');
xlim(ax, pad(gx)); ylim(ax, [0 12]);
plot(ax, gx(1), gy(1), 's', 'MarkerSize', 4.5, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
place_label(ax, LS, ST, 'x', refLab{1});
place_label(ax, LS, ST, 'y', refLab{2});
mm_letter(figS, LS, bLeft - LS.yl - LS.letter, letS, 'b', ST);
legend_row_mm(figS, LS, legS, {
    {'line', colS, '-'}, 'Knee speed'; {'line', colE, '-'}, 'Tracking error';
    {'marker', 'o', colE, colE, 2.5}, 'Flexion'; {'marker', 'o', 'w', colE, 2.5}, 'Extension';
    {'marker', 's', 'k', 'w', 4.5}, 'Flexion start'; {'line', 'k', '-'}, 'Least-squares line'}, 4, ST);
save_all(figS, figDir, 'figureS_speed_error', {'pdf', 'png', 'eps', 'svg'});
fprintf('          group-average error vs speed: r %.3f at zero lag\n', rE);

%% Supplementary figure: time-locking test and theta lag (figureS_po_timelock)
fprintf('Step 4/4  Supplementary figure, %d phase shifts for the null ranges ...\n', N_SHIFT);
rs = RandStream('twister', 'Seed', RNG_SEED);
combos = {'theta_spd', 'theta_err', 'alpha_spd', 'alpha_err'};
cName  = {'Theta\newlinevs speed', 'Theta\newlinevs error', 'Alpha\newlinevs speed', 'Alpha\newlinevs error'};
cCol   = {colT, colT, colA, colA}; filled = [true false true false];
LS.W = 180; LS.H = 68; LS.yTick = L.yTick; LS.xTick = L.xTick; LS.labRow = L.labRow;
LS.yGap = L.yGap; LS.xGap = L.xGap;
sb = 16; sH = 44;
figS = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 LS.W/10 LS.H/10], ...
    'Renderer', p.plot.renderer);
ax = mm_axes(figS, LS, L.letter + L.yl, sb, 100, sH);
for k = 1:4
    S = RC.(combos{k});
    [nP, nU] = size(S.rAll);
    n0 = nan(N_SHIFT, 1);
    for s = 1:N_SHIFT
        kk = randi(rs, nU, nP, 1) - 1;
        n0(s) = mean(S.rAll(sub2ind([nP nU], (1:nP).', mod(-kk, nU) + 1)));
    end
    q = quantile(n0, [0.025 0.975]);
    patch(ax, k + [-0.32 0.32 0.32 -0.32], q([1 1 2 2]), [0.85 0.85 0.85], 'EdgeColor', 'none');
    jit = linspace(-0.18, 0.18, nP);
    if filled(k), fc = cCol{k}; else, fc = 'w'; end
    plot(ax, k + jit, S.r0, 'o', 'MarkerSize', 3, 'MarkerFaceColor', fc, 'MarkerEdgeColor', cCol{k}, 'LineWidth', 0.6);
    plot(ax, k + [-0.3 0.3], S.r0mean * [1 1], '-k', 'LineWidth', 1.5);
    pt = p_text(S.p0Holm);   % Holm over the 8 zero-lag tests (2 clusters x 2 bands x 2 references)
    text(ax, k, 1.12, ['{\itp}_{Holm}' pt(2:end)], 'HorizontalAlignment', 'center', 'FontName', ST.font, 'FontSize', ST.tick);
end
yline(ax, 0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', ST.axLW);
set(ax, 'XLim', [0.4 4.6], 'XTick', 1:4, 'XTickLabel', cName, 'TickLabelInterpreter', 'tex', 'YLim', [-0.8 1.2], 'YTick', -0.5:0.5:1, ...
    'FontName', ST.font, 'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'TickDir', 'in', 'Layer', 'top');
place_label(ax, LS, ST, 'y', 'Correlation at zero lag (r)');
mm_letter(figS, LS, 0, sb + sH + 2, 'a', ST);
axA = ax; wA = 100;   % panel a handle and width (mm), for matching tick lengths

bL = L.letter + L.yl + 100 + 14 + L.yl;
ax = mm_axes(figS, LS, bL, sb, rightEdge - bL, sH);
refs = {'theta_spd', 'theta_err'};
for k = 1:2
    S = RC.(refs{k});
    jit = linspace(-0.15, 0.15, numel(S.lag));
    if k == 1, fc = colT; else, fc = 'w'; end
    plot(ax, k - 0.12 + jit, S.lag, 'o', 'MarkerSize', 3, 'MarkerFaceColor', fc, 'MarkerEdgeColor', colT, 'LineWidth', 0.6);
    errorbar(ax, k + 0.25, S.common, S.common - S.ci(1), S.ci(2) - S.common, 's', 'Color', 'k', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 4, 'LineWidth', 1, 'CapSize', 3);
end
yline(ax, 0, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', ST.axLW);
set(ax, 'XLim', [0.4 2.6], 'XTick', 1:2, 'XTickLabel', {'vs speed', 'vs error'}, 'YLim', [-25 25], ...
    'YTick', -20:10:20, 'FontName', ST.font, 'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', ...
    'TickDir', 'in', 'Layer', 'top');
place_label(ax, LS, ST, 'y', 'Theta lag (% of cycle)');
mm_letter(figS, LS, bL - L.yl - L.letter, sb + sH + 2, 'b', ST);
% TickLength is relative to the longest side of each axes, so scale panel a's
% to give the same physical tick length as panel b.
axA.TickLength = ax.TickLength * max(rightEdge - bL, sH) / max(wA, sH);
axL = axes('Parent', figS, 'Units', 'normalized', 'Position', [0 0 1 5/LS.H], 'Visible', 'off'); hold(axL, 'on');
hL = [plot(axL, nan, nan, 'o', 'MarkerSize', 3, 'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerEdgeColor', [0.3 0.3 0.3]), ...
      plot(axL, nan, nan, 'o', 'MarkerSize', 3, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.3 0.3 0.3]), ...
      plot(axL, nan, nan, '-k', 'LineWidth', 1.5), ...
      patch(axL, nan(1, 4), nan(1, 4), [0.85 0.85 0.85], 'EdgeColor', 'none'), ...
      plot(axL, nan, nan, 'sk', 'MarkerFaceColor', 'k', 'MarkerSize', 4)];
lg = legend(axL, hL, {'One participant, vs speed', 'One participant, vs error', 'Group mean', ...
    '95% range of the mean under random phase shifts', 'Circular mean, 95% interval'}, ...
    'Orientation', 'horizontal', 'Box', 'off', 'FontName', ST.font, 'FontSize', ST.tick, 'Location', 'south');
lg.ItemTokenSize = [10 6];
save_all(figS, figDir, 'figureS_po_timelock', {'pdf', 'png', 'eps', 'svg'});
fprintf('Written to %s\n', figDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================
function c = colRef(k, a, b)
if k == 1, c = a; else, c = b; end
end

function s = fmt_p(pv)
if pv < 0.001, s = '< 0.001'; else, s = sprintf('= %.3f', pv); end
end

function legend_row_mm(fig, L, y, items, gapMM, ST)
%LEGEND_ROW_MM  One centred row of legend items at height Y (mm from the
%   bottom of the page). ITEMS is {key, label; ...}; a key is
%   {'line', colour, style}, {'marker', shape, face, edge, size} or
%   {'none'} (label only, e.g. a lead-in). Each
%   label is measured after drawing, so the gap between the end of one label
%   and the next key is exactly GAPMM.
ax = axes('Parent', fig, 'Units', 'normalized', 'Position', [0 0 1 1], 'Visible', 'off', ...
    'XLim', [0 L.W], 'YLim', [0 L.H]); hold(ax, 'on');
keyMM = 5; padMM = 1.2; n = size(items, 1);
hT = gobjects(n, 1); wT = zeros(n, 1);
for k = 1:n
    hT(k) = text(ax, 0, y, items{k, 2}, 'FontName', ST.font, 'FontSize', ST.tick, ...
        'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
    ex = hT(k).Extent; wT(k) = ex(3);
end
hasKey = cellfun(@(c) ~strcmp(c{1}, 'none'), items(:, 1));
total = sum(hasKey) * (keyMM + padMM) + sum(wT) + (n - 1) * gapMM;
x0 = (L.W - total) / 2;
for k = 1:n
    key = items{k, 1};
    switch key{1}
        case 'line'
            plot(ax, x0 + [0 keyMM], [y y], key{3}, 'Color', key{2}, 'LineWidth', 1.5);
        case 'marker'
            plot(ax, x0 + keyMM/2, y, key{2}, 'MarkerFaceColor', key{3}, 'MarkerEdgeColor', key{4}, ...
                'MarkerSize', key{5}, 'LineWidth', 0.5);
        case 'patch'
            patch(ax, x0 + [0 keyMM keyMM 0], y + [-1.2 -1.2 1.2 1.2], key{2}, 'EdgeColor', 'none');
    end
    if hasKey(k), kw = keyMM + padMM; else, kw = 0; end
    hT(k).Position = [x0 + kw, y, 0];
    x0 = x0 + kw + wT(k) + gapMM;
end
end

function s = p_text(pv)
if pv < 0.001, s = 'p < 0.001'; else, s = sprintf('p = %.3f', pv); end
end

function h = band_line(ax, x, M, col, lw)
% Group mean +/- s.e.m. Curves are drawn at 1.5 pt, as the condition curves
% in Figures 2 to 4 (author decision, 13 Nov 2026).
ok = all(isfinite(M), 2);
m = mean(M(ok, :), 1); se = std(M(ok, :), 0, 1) / sqrt(sum(ok));
fill(ax, [x, fliplr(x)], [m - se, fliplr(m + se)], col, 'FaceAlpha', 0.2, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
h = plot(ax, x, m, '-', 'Color', col, 'LineWidth', lw);
end

function ST = figure_style(p)
%FIGURE_STYLE  The Figure 3/4 typography and line weights from ersp_params.
ST.font   = p.plot.fontName;          ST.tick  = p.plot.tickFontSize;
ST.label  = p.plot.labelFontSize;     ST.event = p.plot.eventFontSize;
ST.letter = p.plot.panelLabelFontSize; ST.letterWeight = p.plot.panelLabelFontWeight;
ST.axLW   = p.plot.axisLineWidth;     ST.evColor = p.plot.eventLineColor;
ST.evLW   = p.plot.eventLineWidth;    ST.evLabels = p.plot.eventLabels;
ST.evInsetMM = p.plot.eventLabelInsetMM;   % fixed mm from the axes edge, as in Figures 2 to 4
ST.cycleTicks = p.plot.cycleTicks;    ST.maskColor = p.plot.maskColor;
ST.maskLW = p.plot.maskLineWidth;     ST.fontSize = p.plot.fontSize;
end

function place_label(ax, L, ST, side, str)
%PLACE_LABEL  Axis title at a fixed distance from the axes, as Figures 3 and
%   4 do it (plot_cluster_pair_figure): beyond the tick-label row and the
%   gap of ersp_params, centred in the title row. SIDE is 'x' (below), 'y'
%   (left) or 'yr' (right). Positions are in axes-normalised units, so they
%   depend on the axes size in mm, read from its Position.
pos = ax.Position; wMM = pos(3) * L.W; hMM = pos(4) * L.H;
yOff = (L.yTick + L.yGap + L.labRow/2) / wMM;
xOff = (L.xTick + L.xGap + L.labRow/2) / hMM;
switch side
    case 'x',  xy = [0.5, -xOff];   rot = 0;
    case 'y',  xy = [-yOff, 0.5];   rot = 90;
    case 'yr', xy = [1 + yOff, 0.5]; rot = 90;
end
text(ax, xy(1), xy(2), str, 'Units', 'normalized', 'Rotation', rot, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontName', ST.font, 'FontSize', ST.label, 'Color', 'k', 'Clipping', 'off');
end

function ax = mm_axes(fig, L, left, bottom, w, h)
ax = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', [left/L.W, bottom/L.H, w/L.W, h/L.H]);
hold(ax, 'on');
end

function style_cycle_axes(ax, evX, ST, showTickLabels)
%STYLE_CYCLE_AXES  Figure 3/4 axes: box on, ticks at the events, mid-event line.
xline(ax, evX(2), '--', 'Color', ST.evColor, 'LineWidth', ST.evLW, 'HandleVisibility', 'off', 'Tag', 'nc_frame');
set(ax, 'XLim', [evX(1) evX(end)], 'XTick', evX, 'FontName', ST.font, ...
    'FontSize', ST.tick, 'LineWidth', ST.axLW, 'Box', 'on', 'Layer', 'top', ...
    'TickDir', 'in');
if showTickLabels, set(ax, 'XTickLabel', ST.cycleTicks); else, set(ax, 'XTickLabel', []); end
ax.XLabel.FontSize = ST.label; ax.YLabel.FontSize = ST.label;
if numel(ax.YAxis) > 1, ax.YAxis(2).Label.FontSize = ST.label; end
end

function draw_event_labels(ax, evX, ST, rowMM, axHmm)
%DRAW_EVENT_LABELS  FlxS, FlxE/ExtS, ExtE rotated in a row above the axes,
%   the outer two inset from the axes edges as in plot_cluster_pair_figure.
yNorm = 1 + (rowMM/2) / axHmm;
for i = 1:numel(evX)
    xn = (evX(i) - evX(1)) / (evX(end) - evX(1));
    inset = mm_to_axes_width(ax, ST.evInsetMM);
    if i == 1, xn = xn + inset; elseif i == numel(evX), xn = xn - inset; end
    [xD, yD] = norm_to_data(ax, xn, yNorm);
    text(ax, xD, yD, ST.evLabels{i}, 'Rotation', 90, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontName', ST.font, 'FontSize', ST.event, 'Clipping', 'off');
end
end

function mm_letter(fig, L, left, bottom, letter, ST)
annotation(fig, 'textbox', [left/L.W, bottom/L.H, 5/L.W, 5/L.H], 'String', letter, ...
    'FontName', ST.font, 'FontSize', ST.letter, 'FontWeight', ST.letterWeight, ...
    'EdgeColor', 'none', 'Margin', 0, 'VerticalAlignment', 'bottom');
end

function save_all(fig, outDir, name, formats)
apply_nc_figure_style(fig);   % NC minimums: Arial, text >= 5 pt, lines >= 1 pt
for f = formats
    switch f{1}
        case 'png', exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 600);
        case 'pdf', exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
        case 'eps', exportgraphics(fig, fullfile(outDir, [name '.eps']), 'ContentType', 'vector');
        case 'svg', print(fig, fullfile(outDir, [name '.svg']), '-dsvg');
    end
end
fprintf('          %s\n', name);
end

function f = mm_to_axes_width(ax, mm)
% A horizontal distance in mm as a fraction of AX's width.
u = ax.Units; ax.Units = 'centimeters'; w = ax.Position(3) * 10; ax.Units = u;
f = mm / w;
end

function [x, y] = norm_to_data(ax, xn, yn)
% Normalized axes position to data units. Rotated text placed in normalized
% (or centimetre) units exports about 0.12 mm right of the same text placed
% in data units (MATLAB R2025b and R2026b, measured 14 Nov 2026), so the event
% labels are positioned in data units, as in Figure 2.
x = lim_at(xlim(ax), xn, ax.XScale, ax.XDir);
y = lim_at(ylim(ax), yn, ax.YScale, ax.YDir);
end

function v = lim_at(l, f, scale, dir)
if strcmp(dir, 'reverse'), f = 1 - f; end
if strcmp(scale, 'log'), v = 10.^(log10(l(1)) + f * diff(log10(l)));
else, v = l(1) + f * diff(l); end
end
