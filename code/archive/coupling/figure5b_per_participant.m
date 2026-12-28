%FIGURE5B_PER_PARTICIPANT  Figure 5b, the lagged correlation, per participant.
%
%   One tile per participant, the group first. Each tile shows, as in Fig. 5b:
%     solid    correlation of power with tracking error, every trial as
%              recorded, theta and alpha
%     dashed   the same after the participant's condition-mean waveform is
%              removed from both signals (trial-wise residuals)
%     grey     pointwise 2.5-97.5% permutation null of the residuals, from
%              shuffling that participant's trial labels within condition
%     coloured (optional, SHOW_ACTUAL_NULL) the null of the solid lines,
%              which is NOT centred on zero because shuffled trials still
%              share the cycle
%   Curves are averaged over the three conditions, as in Fig. 5b.
%
%   Computed from the .icatimef files with the Figure 5 pipeline unchanged
%   (ensure_coupling_inputs, prepare_trial_matrices, crosscorr_permutation,
%   settings from coupling_config), so the group tile must reproduce Fig. 5b.
%   The group tile uses the same seeds as run_cross_correlation.
%
%   Save in code/coupling/checks/, open, press Run.
%   Output: <repo>/figures/Figure5/qc/figure5b_per_participant.{pdf,png,mat}
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/coupling/checks/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('figure5b_per_participant');
end
addpath(fullfile(fileparts(fileparts(fileparts(thisFile))), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);

%% Run-time choices
NPERM_SUBJECT    = 500;     % permutations per participant, band, condition
NPERM_GROUP      = C.nPerm; % group tile, as in the paper
SHOW_ACTUAL_NULL = true;    % also draw the null of the solid (as recorded) lines

outDir = fullfile(C.files.figureDir, 'qc');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end

%% Step 1. Inputs, from the .icatimef files
fprintf('Step 1/4  Loading pairing, warped error and power from the .icatimef files ...\n');
in = ensure_coupling_inputs(C, 'needPower', true, ...
    'rebuildPairing', false, 'rebuildError', false);

fprintf('Step 2/4  Building the trial matrices (same call as Figure 5) ...\n');
data = prepare_trial_matrices(in.pow, in.trk, in.pairing, C.bands, ...
    'aggregate', C.aggregate, 'dropZeroScore', C.dropZeroScore, ...
    'dropOutlierCycles', C.dropOutlierCycles, 'baseline', C.baseline, ...
    'conditions', C.conditions, 'verbose', false);

pctPerSample = (in.axis.pct(end) - in.axis.pct(1)) / (numel(in.axis.pct) - 1);
maxLagSamp   = round(C.maxLagPct / pctPerSample);
lagPct       = (-maxLagSamp:maxLagSamp) * pctPerSample;

bandNames = fieldnames(C.bands);
modes     = {'actual', 'residual'};
nCond     = numel(C.conditions);
subs      = data.subject(:);
has       = find(~cellfun(@isempty, data.E(:, 1)));
nLag      = numel(lagPct);

%% Step 3. Correlations and nulls
% R.(mode).(band) is [nTiles x nLag], tile 1 = group, then participants.
% Lo/Hi hold the pointwise null, averaged over conditions.
fprintf('Step 3/4  Cross-correlations and permutation nulls ...\n');
nTile = 1 + numel(has);
for m = 1:numel(modes)
    for b = 1:numel(bandNames)
        R.(modes{m}).(bandNames{b})  = nan(nTile, nLag);
        Lo.(modes{m}).(bandNames{b}) = nan(nTile, nLag);
        Hi.(modes{m}).(bandNames{b}) = nan(nTile, nLag);
    end
end

for t = 1:nTile
    if t == 1
        rows = has; label = 'group'; nPerm = NPERM_GROUP;
    else
        rows = has(t - 1); label = sprintf('S%d', subs(rows)); nPerm = NPERM_SUBJECT;
    end
    fprintf('          %s\n', label);
    for m = 1:numel(modes)
        for b = 1:numel(bandNames)
            band = bandNames{b};
            r = nan(nCond, nLag); lo = r; hi = r;
            for c = 1:nCond
                [Ec, Pc] = mode_signals(data.E(rows, c), data.P.(band)(rows, c), modes{m});
                % same seed rule as run_cross_correlation (m there counts mean=1)
                seed = C.rngSeed + 1000*(m + 1) + 100*b + c;
                st = crosscorr_permutation(Ec, Pc, 'maxLag', maxLagSamp, ...
                    'nPerm', nPerm, 'rngSeed', seed);
                r(c, :) = st.groupMean; lo(c, :) = st.nullLo; hi(c, :) = st.nullHi;
            end
            R.(modes{m}).(band)(t, :)  = mean(r, 1);    % collapse_conditions
            Lo.(modes{m}).(band)(t, :) = mean(lo, 1);
            Hi.(modes{m}).(band)(t, :) = mean(hi, 1);
        end
    end
end
names = [{sprintf('Group (n = %d)', numel(has))}; ...
    arrayfun(@(s) sprintf('S%d', s), subs(has), 'UniformOutput', false)];
save(fullfile(outDir, 'figure5b_per_participant.mat'), 'R', 'Lo', 'Hi', ...
    'lagPct', 'names', 'NPERM_SUBJECT', 'NPERM_GROUP', '-v7');

%% Step 4. Figure
fprintf('Step 4/4  Drawing ...\n');
col  = struct('theta', [0.29 0.25 0.63], 'alpha', [0.07 0.53 0.06]);
nCol = 4; nRow = ceil((nTile + 1) / nCol);
fig  = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 36 8.5*nRow]);
tl   = tiledlayout(fig, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');

allR = [R.actual.theta(:); R.actual.alpha(:); R.residual.theta(:); R.residual.alpha(:)];
if SHOW_ACTUAL_NULL
    allR = [allR; Lo.actual.theta(:); Hi.actual.theta(:); Lo.actual.alpha(:); Hi.actual.alpha(:)];
end
yl = max(abs(allR)) * [-1.08 1.08];                     % shared across tiles

i0 = find(abs(lagPct) == min(abs(lagPct)), 1);
for t = 1:nTile
    ax = nexttile(tl); hold(ax, 'on');
    % residual null, widest over the two bands, as in Fig. 5b
    lo = min(Lo.residual.theta(t, :), Lo.residual.alpha(t, :));
    hi = max(Hi.residual.theta(t, :), Hi.residual.alpha(t, :));
    fill(ax, [lagPct fliplr(lagPct)], [lo fliplr(hi)], [0.88 0.88 0.88], 'EdgeColor', 'none');
    if SHOW_ACTUAL_NULL
        for b = 1:numel(bandNames)
            c = col.(bandNames{b});
            fill(ax, [lagPct fliplr(lagPct)], ...
                [Lo.actual.(bandNames{b})(t, :) fliplr(Hi.actual.(bandNames{b})(t, :))], ...
                c, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        end
    end
    yline(ax, 0, '-', 'Color', [0.7 0.7 0.7]);
    xline(ax, 0, '--', 'Color', [0.7 0.7 0.7]);
    for b = 1:numel(bandNames)
        c = col.(bandNames{b});
        plot(ax, lagPct, R.actual.(bandNames{b})(t, :), '-', 'Color', c, 'LineWidth', 1.9);
        plot(ax, lagPct, R.residual.(bandNames{b})(t, :), '--', 'Color', c, 'LineWidth', 1.2);
    end
    title(ax, sprintf('%s   r(0): \\theta %.2f, \\alpha %.2f', names{t}, ...
        R.actual.theta(t, i0), R.actual.alpha(t, i0)), 'FontSize', 8, 'FontWeight', 'normal');
    xlim(ax, [-C.maxLagPct C.maxLagPct]); xticks(ax, [-C.maxLagPct 0 C.maxLagPct]);
    ylim(ax, yl); set(ax, 'FontSize', 7, 'Box', 'off');
end

ax = nexttile(tl); hold(ax, 'on'); axis(ax, 'off');
h = gobjects(0); lab = {};
h(end+1) = plot(ax, nan, nan, '-', 'Color', col.theta, 'LineWidth', 1.9); lab{end+1} = 'theta';
h(end+1) = plot(ax, nan, nan, '-', 'Color', col.alpha, 'LineWidth', 1.9); lab{end+1} = 'alpha';
h(end+1) = plot(ax, nan, nan, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.9); lab{end+1} = 'every trial, as recorded';
h(end+1) = plot(ax, nan, nan, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2); lab{end+1} = 'trial-wise residuals';
h(end+1) = fill(ax, nan, nan, [0.88 0.88 0.88], 'EdgeColor', 'none'); lab{end+1} = 'pointwise null, residuals';
if SHOW_ACTUAL_NULL
    h(end+1) = fill(ax, nan, nan, [0.5 0.5 0.5], 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    lab{end+1} = 'pointwise null, as recorded';
end
legend(ax, h, lab, 'Location', 'west', 'Box', 'off', 'FontSize', 9);

xlabel(tl, 'lag (% of cycle), power follows error at positive lag');
ylabel(tl, 'correlation with tracking error, r');
title(tl, sprintf(['Figure 5b per participant, %s, conditions averaged. ' ...
    'Participant nulls: %d permutations of that participant''s trials'], ...
    strrep(C.cluster, '_', ' '), NPERM_SUBJECT), 'FontSize', 11);

exportgraphics(fig, fullfile(outDir, 'figure5b_per_participant.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'figure5b_per_participant.png'), 'Resolution', 200);

fprintf('\n%-16s %10s %10s %12s %12s\n', 'tile', 'theta r(0)', 'alpha r(0)', ...
    'theta peak', 'at lag %');
for t = 1:nTile
    [pk, ip] = max(abs(R.actual.theta(t, :)));
    fprintf('%-16s %10.2f %10.2f %12.2f %12.1f\n', names{t}, ...
        R.actual.theta(t, i0), R.actual.alpha(t, i0), ...
        sign(R.actual.theta(t, ip)) * pk, lagPct(ip));
end
fprintf('\nWritten to %s\n', outDir);


%% Local functions
function [Ecell, Pcell] = mode_signals(Ein, Pin, mode)
%MODE_SIGNALS  Copy of the function in run_cross_correlation.
Ecell = cell(size(Ein)); Pcell = cell(size(Pin));
for s = 1:numel(Ein)
    E = Ein{s}; P = Pin{s};
    if isempty(E) || isempty(P) || size(E, 1) < 2, continue, end
    switch mode
        case 'actual'
            Ecell{s} = E; Pcell{s} = P;
        case 'residual'
            Ecell{s} = E - mean(E, 1); Pcell{s} = P - mean(P, 1);
    end
end
end
