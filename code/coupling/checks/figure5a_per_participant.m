%FIGURE5A_PER_PARTICIPANT  Figure 5a signals per participant, Fig. 3/4 pipeline.
%
%   Band power is computed exactly as for Figures 3 and 4
%   (compute/compute_cluster_ersp.m and figures/bandstats/compute_band_stats.m):
%
%     1  power = |z|^2 of the cluster component, from S<n>.icatimef, cropped
%        to times < the last warp landmark (the compute_cluster_ersp rule)
%     2  cycle-level QC per condition with flag_bad_trials and the p.qc
%        settings of ersp_params. Each .icatimef epoch is ONE movement cycle,
%        so single cycles are rejected, not whole trials
%     3  surviving cycles averaged per condition in LINEAR power
%     4  baseline per frequency = mean of the three condition averages over
%        the whole warped cycle, shared by all conditions
%     5  dB = 10*log10(condition average ./ baseline), per frequency
%     6  dB averaged over the band bins, theta 4-<8 Hz, alpha 8-<14 Hz
%
%   So power is in dB relative to the participant's own mean over the cycle
%   and all conditions, and the group curves reproduce the Figure 4 band
%   curves of this cluster. Check that first.
%
%   SD bands. Each surviving cycle is put on the same scale,
%   10*log10(cycle ./ baseline) per frequency, then band averaged, and the SD
%   is taken across cycles. The mean curve itself is the step-5 value (log of
%   the mean), so the band is centred on the Figure 4 curve, not on the mean
%   of the per-cycle dB.
%
%   Tracking error. In degrees (absolute error), taken from the same surviving
%   cycles, paired to the EEG epochs through the epoch pairing map of the
%   coupling analysis. A surviving cycle whose trial never reached the
%   experiment stream has no error value and is left out of the error only.
%   No score-zero filter is applied, because Figures 3 and 4 apply none.
%
%   Outputs, in <repo>/figures/Figure5/qc/
%     figure5a_per_participant.{pdf,png}        error (deg, left) and theta,
%                                               alpha (dB, right), conditions
%                                               averaged, one tile each
%     figure5a_per_condition_<signal>.{pdf,png} one signal per figure, Low /
%                                               Medium / High with SD bands
%     figure5a_overlay_per_condition.{pdf,png}  signals x conditions, every
%                                               participant plus the group
%     figure5a_per_participant_data.mat         every curve and count
%
%   Save in code/coupling/checks/, open, press Run. Needs the .icatimef files
%   and, only if the pairing cache is missing, EEGLAB.
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% Bootstrap. This file lives in code/coupling/checks/
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('figure5a_per_participant');
end
addpath(fullfile(fileparts(fileparts(fileparts(thisFile))), 'config'));
cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);
p = ersp_params();

bandNames = fieldnames(C.bands);                    % theta, alpha
condNames = {'Low', 'Medium', 'High'};
nCond     = numel(C.conditions);

outDir = fullfile(C.files.figureDir, 'qc');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end


%% ===========================================================================
%  Step 1. Pairing and warped tracking error (cached inputs of Figure 5)
%  ===========================================================================
fprintf('Step 1/5  Loading the epoch pairing and the warped tracking error ...\n');
in = ensure_coupling_inputs(C, 'needPower', false, ...
    'rebuildPairing', false, 'rebuildError', false);

%% Cluster membership, one component per participant
loaded = load(C.clusterICFile, 'SUBJECTS_ICS');
iClu   = find(strcmp(loaded.SUBJECTS_ICS(:, 1), C.cluster));
if numel(iClu) ~= 1
    error('figure5a:ClusterLookup', 'Cluster %s not found once in %s.', ...
        C.cluster, C.clusterICFile);
end
entry      = loaded.SUBJECTS_ICS{iClu, 2};
memberSubj = C.subjects(entry.Subjects(:));
memberIC   = double(entry.ICs(:));
[memberSubj, o] = sort(memberSubj);  memberIC = memberIC(o);
fprintf('          %s: %d participants\n', C.cluster, numel(memberSubj));


%% ===========================================================================
%  Step 2. Per participant, the Figure 3/4 computation, kept at cycle level
%  ===========================================================================
fprintf('Step 2/5  Computing band power per participant (Fig. 3/4 pipeline) ...\n');

Pc = {};
for si = 1:numel(memberSubj)

    sub     = memberSubj(si);
    compVar = sprintf('comp%d', memberIC(si));
    fprintf('          S%d, %s ... ', sub, compVar);

    tf = load(fullfile(C.paths.icatimef, sprintf('S%d.icatimef', sub)), '-mat', ...
        compVar, 'times', 'freqs', 'trialinfo', 'parameters');
    z  = tf.(compVar);
    pw = real(z .* conj(z));                                    % step 1

    tw    = tf.parameters{find(strcmp(tf.parameters, 'timewarpms'), 1) + 1};
    times = double(tf.times(:)).';
    keepT = times < tw(end);                                    % compute_cluster_ersp rule
    pw    = pw(:, keepT, :);
    pct   = 100 * (times(keepT) - tw(1)) / (tw(end) - tw(1));
    freqs = double(tf.freqs(:)).';

    conds  = cellfun(@to_num, {tf.trialinfo.cond}).';
    trials = cellfun(@to_num, {tf.trialinfo.trial}).';
    uCond  = unique(conds);
    if ~isequal(uCond(:).', C.conditions)
        error('figure5a:Conditions', 'S%d has conditions %s, expected %s.', ...
            sub, mat2str(uCond), mat2str(C.conditions));
    end

    % ---- step 2, cycle-level QC per condition ---------------------------
    good = false(size(conds));
    for c = 1:nCond
        idx   = find(conds == C.conditions(c));
        cells = squeeze(num2cell(pw(:, :, idx), [1 2]));
        [~, isBad] = flag_bad_trials(cells, freqs, trials(idx), ...   % column, as qc table needs
            'HighBand', p.qc.highBand, 'RefBand', p.qc.refBand, ...
            'HotZ', p.qc.hotZ, 'Zth', p.qc.zThreshold, 'CorrType', p.qc.corrType);
        good(idx(~isBad)) = true;
    end

    % ---- steps 3 and 4, linear averages and the shared baseline ---------
    meanTF = cell(1, nCond);
    for c = 1:nCond
        meanTF{c} = mean(pw(:, :, good & conds == C.conditions(c)), 3);
    end
    baseline = mean(mean(cat(3, meanTF{:}), 3), 2);             % nFreq x 1

    % ---- tracking error of every cycle, through the pairing map ---------
    iPair = find([in.pairing.subject] == sub, 1);
    iTrk  = find([in.trk.subject] == sub, 1);
    errCycle = nan(size(pw, 3), numel(in.axis.pct));
    [isKept, posInPair] = ismember((1:size(pw, 3)).', in.pairing(iPair).keepTF);
    [found, rowTrk] = ismember(in.pairing(iPair).pairs, in.trk(iTrk).trialEpoch, 'rows');
    for k = find(isKept).'
        j = posInPair(k);
        if found(j), errCycle(k, :) = in.trk(iTrk).error(rowTrk(j), :); end
    end
    % The error was warped onto the Figure 5 axis. If the Fig. 3/4 crop gives
    % a different set of samples, resample onto it.
    if numel(in.axis.pct) ~= numel(pct) || max(abs(in.axis.pct(:).' - pct)) > 1e-6
        errCycle = interp1(in.axis.pct(:), errCycle.', pct(:), 'linear', NaN).';
    end

    % ---- steps 5 and 6, and the per-cycle values for the SD -------------
    S = struct('subject', sub, 'ic', memberIC(si), 'pct', pct, ...
        'nTotal', zeros(1, nCond), 'nGood', zeros(1, nCond), 'nError', zeros(1, nCond));
    for b = 1:numel(bandNames)
        fIdx = freqs >= C.bands.(bandNames{b})(1) & freqs < C.bands.(bandNames{b})(2);
        M = nan(nCond, numel(pct)); D = M;
        for c = 1:nCond
            sel = good & conds == C.conditions(c);
            M(c, :) = mean(10*log10(meanTF{c}(fIdx, :) ./ baseline(fIdx)), 1);   % = Fig. 3/4
            cyc     = 10*log10(pw(fIdx, :, sel) ./ baseline(fIdx));             % per cycle
            D(c, :) = std(squeeze(mean(cyc, 1)).', 0, 1);
        end
        S.mean.(bandNames{b}) = M;
        S.sd.(bandNames{b})   = D;
    end
    Me = nan(nCond, numel(pct)); De = Me;
    for c = 1:nCond
        sel = good & conds == C.conditions(c) & all(isfinite(errCycle), 2);
        Me(c, :) = mean(errCycle(sel, :), 1);
        De(c, :) = std(errCycle(sel, :), 0, 1);
        S.nTotal(c) = sum(conds == C.conditions(c));
        S.nGood(c)  = sum(good & conds == C.conditions(c));
        S.nError(c) = sum(sel);
    end
    S.mean.error = Me;
    S.sd.error   = De;

    Pc{end+1} = S; %#ok<SAGROW>
    fprintf('cycles kept %s of %s, with error %s\n', ...
        mat2str(S.nGood), mat2str(S.nTotal), mat2str(S.nError));
end

P     = [Pc{:}];
pct   = P(1).pct;
for k = 2:numel(P)
    if numel(P(k).pct) ~= numel(pct) || max(abs(P(k).pct - pct)) > 1e-6
        error('figure5a:Axis', 'S%d has a different cycle axis.', P(k).subject);
    end
end
x     = (pct - pct(1)) / (pct(end) - pct(1)) * 100;          % 0 to 100, as in Fig. 5a
xEdge = (100*in.axis.warpFrac - pct(1)) / (pct(end) - pct(1)) * 100;
nP    = numel(P);

save(fullfile(outDir, 'figure5a_per_participant_data.mat'), 'P', 'C', 'pct', '-v7');


%% ===========================================================================
%  Step 3. Combined figure, conditions averaged
%  ===========================================================================
%  Condition-averaged curve = mean of the three condition curves, as Fig. 3/4
%  would give when collapsed over conditions. SD band = root mean square of
%  the three within-condition SDs, so it shows cycle-to-cycle scatter and not
%  the difference between conditions.
fprintf('Step 3/5  Combined figure ...\n');

colE = [0.23 0.23 0.23]; colT = [0.29 0.25 0.63]; colA = [0.07 0.53 0.06];
nCol = 4; nRow = ceil((nP + 2) / nCol);

collapse = @(M) mean(M, 1);
rmsSD    = @(D) sqrt(mean(D.^2, 1));

tiles = struct('name', {}, 'e', {}, 't', {}, 'a', {}, 'es', {}, 'ts', {}, 'as', {}, 'n', {});
Eall = cell2mat(arrayfun(@(s) collapse(s.mean.error), P(:), 'UniformOutput', false));
Tall = cell2mat(arrayfun(@(s) collapse(s.mean.theta), P(:), 'UniformOutput', false));
Aall = cell2mat(arrayfun(@(s) collapse(s.mean.alpha), P(:), 'UniformOutput', false));
sem  = @(X) std(X, 0, 1) / sqrt(size(X, 1));
tiles(1) = struct('name', sprintf('Group (n = %d), s.e.m.', nP), ...
    'e', mean(Eall, 1), 't', mean(Tall, 1), 'a', mean(Aall, 1), ...
    'es', sem(Eall), 'ts', sem(Tall), 'as', sem(Aall), 'n', sum([P.nGood]));
for k = 1:nP
    tiles(end+1) = struct('name', sprintf('S%d, SD', P(k).subject), ...
        'e', Eall(k, :), 't', Tall(k, :), 'a', Aall(k, :), ...
        'es', rmsSD(P(k).sd.error), 'ts', rmsSD(P(k).sd.theta), ...
        'as', rmsSD(P(k).sd.alpha), 'n', sum(P(k).nGood)); %#ok<SAGROW>
end

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 40 9*nRow]);
tl  = tiledlayout(fig, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
summary = zeros(numel(tiles), 4);
for k = 1:numel(tiles)
    d  = tiles(k);
    ax = nexttile(tl); hold(ax, 'on');
    pe = cycle_peaks(pct, d.e, in.axis.warpFrac);
    pt = cycle_peaks(pct, d.t, in.axis.warpFrac);
    pa = cycle_peaks(pct, d.a, in.axis.warpFrac);

    yyaxis(ax, 'left');
    for i = pe, xline(ax, x(i), ':', 'Color', [0.6 0.6 0.6]); end
    xline(ax, xEdge, '--', 'Color', [0.6 0.6 0.6]);
    shade(ax, x, d.e, d.es, colE);
    plot(ax, x, d.e, '-', 'Color', colE, 'LineWidth', 2.2);
    plot(ax, x(pe), d.e(pe), 'o', 'Color', colE, 'MarkerFaceColor', colE, 'MarkerSize', 4);
    fit_ylim(ax, [d.e - d.es, d.e + d.es]);
    ax.YAxis(1).Color = colE;

    yyaxis(ax, 'right');
    shade(ax, x, d.t, d.ts, colT); shade(ax, x, d.a, d.as, colA);
    plot(ax, x, d.t, '-', 'Color', colT, 'LineWidth', 1.8);
    plot(ax, x, d.a, '-', 'Color', colA, 'LineWidth', 1.8);
    plot(ax, x(pt), d.t(pt), 'o', 'Color', colT, 'MarkerFaceColor', colT, 'MarkerSize', 4);
    plot(ax, x(pa), d.a(pa), 'o', 'Color', colA, 'MarkerFaceColor', colA, 'MarkerSize', 4);
    fit_ylim(ax, [d.t - d.ts, d.t + d.ts, d.a - d.as, d.a + d.as]);
    ax.YAxis(2).Color = [0.3 0.3 0.3];

    rT = corr_vec(d.e, d.t); rA = corr_vec(d.e, d.a); off = x(pt) - x(pe);
    summary(k, :) = [rT, rA, off];
    title(ax, {sprintf('%s (%d cycles)   r_\\theta = %.2f   r_\\alpha = %.2f', ...
        d.name, d.n, rT, rA), ...
        sprintf('\\theta peak - error peak: %+.0f%% / %+.0f%%', off(1), off(2))}, ...
        'FontSize', 8, 'FontWeight', 'normal');
    xlim(ax, [0 100]); xticks(ax, 0:25:100); set(ax, 'FontSize', 7, 'Box', 'off');
end
ax = nexttile(tl); hold(ax, 'on'); axis(ax, 'off');
plot(ax, nan, nan, '-', 'Color', colE, 'LineWidth', 2.2);
plot(ax, nan, nan, '-', 'Color', colT, 'LineWidth', 1.8);
plot(ax, nan, nan, '-', 'Color', colA, 'LineWidth', 1.8);
legend(ax, {'tracking error, deg (left)', 'theta power, dB (right)', ...
    'alpha power, dB (right)'}, 'Location', 'west', 'Box', 'off', 'FontSize', 9);
xlabel(tl, 'movement cycle (%)');
title(tl, sprintf(['%s, conditions averaged. Power in dB re participant baseline ' ...
    '(Fig. 3/4). Shading: SD across cycles (group: s.e.m. across participants)'], ...
    strrep(C.cluster, '_', ' ')), 'FontSize', 11);
save_fig(fig, outDir, 'figure5a_per_participant');

fprintf('\n%-24s %8s %8s %12s %12s\n', 'tile', 'r theta', 'r alpha', 'offset 1 %', 'offset 2 %');
for k = 1:numel(tiles)
    fprintf('%-24s %8.2f %8.2f %12.0f %12.0f\n', tiles(k).name, summary(k, :));
end


%% ===========================================================================
%  Step 4. One figure per signal, conditions separately
%  ===========================================================================
fprintf('\nStep 4/5  Per-condition figures ...\n');
condCol = pressure_colours(cfg);
sigs = struct('field', {'error', 'theta', 'alpha'}, ...
    'name', {'tracking error', 'theta power', 'alpha power'}, ...
    'unit', {'deg', 'dB re participant baseline', 'dB re participant baseline'});

for g = 1:numel(sigs)
    f = sigs(g).field;
    stack = arrayfun(@(s) s.mean.(f), P, 'UniformOutput', false);
    stack = cat(3, stack{:});                               % nCond x nPct x nP

    figC = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 40 9*nRow]);
    tlC  = tiledlayout(figC, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
    draw_conditions(nexttile(tlC), x, xEdge, mean(stack, 3), ...
        std(stack, 0, 3) / sqrt(nP), condCol, sprintf('Group (n = %d), s.e.m.', nP));
    for k = 1:nP
        draw_conditions(nexttile(tlC), x, xEdge, P(k).mean.(f), P(k).sd.(f), condCol, ...
            sprintf('S%d (%d / %d / %d cycles), SD', P(k).subject, ...
            ternary(strcmp(f, 'error'), P(k).nError, P(k).nGood)));
    end
    ax = nexttile(tlC); hold(ax, 'on'); axis(ax, 'off');
    for c = 1:nCond, plot(ax, nan, nan, '-', 'Color', condCol(c, :), 'LineWidth', 1.8); end
    legend(ax, compose('%s (%g bar)', string(condNames(:)), C.conditions(:)), ...
        'Location', 'west', 'Box', 'off', 'FontSize', 9);
    xlabel(tlC, 'movement cycle (%)');
    ylabel(tlC, sprintf('%s (%s)', sigs(g).name, sigs(g).unit));
    title(tlC, sprintf(['%s per participant and condition, %s. Shading: SD across ' ...
        'cycles (group: s.e.m. across participants)'], sigs(g).name, ...
        strrep(C.cluster, '_', ' ')), 'FontSize', 11);
    save_fig(figC, outDir, ['figure5a_per_condition_' f]);
end


%% ===========================================================================
%  Step 5. All participants overlaid, per condition
%  ===========================================================================
fprintf('Step 5/5  Overlay figure ...\n');
subCol = turbo(nP + 2); subCol = subCol(2:end-1, :);
figO = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 30 24]);
tlO  = tiledlayout(figO, numel(sigs), nCond, 'TileSpacing', 'compact', 'Padding', 'compact');
for g = 1:numel(sigs)
    f = sigs(g).field;
    stack = arrayfun(@(s) s.mean.(f), P, 'UniformOutput', false);
    stack = cat(3, stack{:});
    lims  = [min(stack(:)), max(stack(:))]; lims = lims + [-0.05 0.05] * diff(lims);
    for c = 1:nCond
        ax = nexttile(tlO); hold(ax, 'on');
        xline(ax, xEdge, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
        for k = 1:nP
            plot(ax, x, stack(c, :, k), '-', 'Color', [subCol(k, :) 0.75], ...
                'LineWidth', 0.8, 'DisplayName', sprintf('S%d', P(k).subject));
        end
        gm = mean(stack(c, :, :), 3); gs = std(stack(c, :, :), 0, 3) / sqrt(nP);
        fill(ax, [x, fliplr(x)], [gm - gs, fliplr(gm + gs)], 'k', ...
            'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, x, gm, '-', 'Color', 'k', 'LineWidth', 2.4, ...
            'DisplayName', sprintf('group (n = %d)', nP));
        ylim(ax, lims); xlim(ax, [0 100]); xticks(ax, 0:25:100);
        set(ax, 'FontSize', 7, 'Box', 'off');
        if g == 1
            title(ax, sprintf('%s (%g bar)', condNames{c}, C.conditions(c)), ...
                'FontSize', 10, 'Color', condCol(c, :));
        end
        if c == 1, ylabel(ax, sprintf('%s (%s)', sigs(g).name, sigs(g).unit), 'FontSize', 8); end
        if g == 1 && c == nCond
            legend(ax, 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 7);
        end
    end
end
xlabel(tlO, 'movement cycle (%)');
title(tlO, sprintf(['Per condition: each participant''s mean curve (thin) and the ' ...
    'group average with s.e.m. (thick), %s'], strrep(C.cluster, '_', ' ')), 'FontSize', 11);
save_fig(figO, outDir, 'figure5a_overlay_per_condition');

fprintf('\nAll outputs written to %s\n', outDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================
function v = to_num(x)
if isnumeric(x), v = double(x); else, v = str2double(x); end
end

function idx = cycle_peaks(pct, m, warpFrac)
%CYCLE_PEAKS  Highest point in each half of the cycle, windows as in
%   plot_figure5_coupling (5% clear of the ends and of the transition).
edge = 100 * warpFrac;
sel  = {pct > 5 & pct < edge - 5, pct > edge + 5 & pct < 97};
idx  = zeros(1, 2);
for h = 1:2
    seg = m; seg(~sel{h}) = -Inf; [~, idx(h)] = max(seg);
end
end

function shade(ax, x, m, s, col)
if all(~isfinite(s)), return, end
fill(ax, [x, fliplr(x)], [m - s, fliplr(m + s)], col, ...
    'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function fit_ylim(ax, v)
lo = min(v, [], 'omitnan'); hi = max(v, [], 'omitnan');
if isfinite(lo) && isfinite(hi) && hi > lo
    ylim(ax, [lo, hi] + [-0.05 0.05] * (hi - lo));
end
end

function draw_conditions(ax, x, xEdge, M, S, col, ttl)
hold(ax, 'on');
xline(ax, xEdge, '--', 'Color', [0.6 0.6 0.6]);
for c = 1:size(M, 1), shade(ax, x, M(c, :), S(c, :), col(c, :)); end
for c = 1:size(M, 1)
    plot(ax, x, M(c, :), '-', 'Color', col(c, :), 'LineWidth', 1.6);
end
xlim(ax, [0 100]); xticks(ax, 0:25:100);
fit_ylim(ax, [M(:) - S(:); M(:) + S(:)].');
title(ax, ttl, 'FontSize', 8, 'FontWeight', 'normal');
set(ax, 'FontSize', 7, 'Box', 'off');
end

function col = pressure_colours(cfg)
col = [0.40 0.65 0.85; 0.95 0.60 0.20; 0.75 0.15 0.15];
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
fprintf('          %s\n', name);
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end

function r = corr_vec(a, b)
a = a(:) - mean(a(:)); b = b(:) - mean(b(:));
r = sum(a .* b) / sqrt(sum(a.^2) * sum(b.^2));
end