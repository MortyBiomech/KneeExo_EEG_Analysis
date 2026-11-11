%FIGURE5_QC_TRIAL_LEVEL  Quality checks on Figure 5 and the trial-level test.
%
%   Answers the two review points raised on Figure 5 (Oct 2026).
%
%   Part 1, from the cached Figure 5 result only (no raw data needed)
%     1a  How the correlation shrinks from the group-mean curves of panel a, to
%         each participant's mean waveform, to single trials (panel b). This is
%         the "the curves look alike but r is low" question.
%     1b  The single-trial ("actual") correlation against ITS OWN permutation
%         null. Panel b shades only the residual null, which is centred on
%         zero, so the heavy line looks far above chance even where it is not.
%
%   Part 2, from the trial-level data (needs the .icatimef files)
%     The test proposed in review: summarise each trial as ONE number per
%     signal (cycle-mean tracking error, cycle-mean band power), correlate the
%     two across trials within participant and condition, and test the group.
%
%     Why this is not redundant with the residual analysis. XCORR_PEARSON
%     removes each trial's own mean before correlating, in both the actual and
%     the residual mode. A trial whose error and power are BOTH raised over the
%     whole cycle therefore contributes nothing to Figure 5 by construction.
%     This test looks at exactly that between-trial level, so it is the
%     complementary question, not a repeat.
%
%     Per participant x condition x band
%       r_pearson   Pearson r, error (deg) vs power (dB, 10*log10 of the
%                   cycle-mean linear power)
%       r_spearman  Spearman rho, same pair, robust to outlying trials
%       r_partial   Pearson r after regressing trial number out of both,
%                   because tracking error falls strongly over the session
%                   and slow EEG drifts could produce a shared trend
%     Group level, per condition and pooled over conditions
%       Fisher z per participant, mean over participants, one-sample t test
%       and Wilcoxon signed-rank test against zero (summary-statistic random
%       effects approach), Benjamini-Hochberg over the 2 bands x 3 conditions
%
%   Outputs, in <repo>/figures/Figure5/qc/
%     figure5_qc.{pdf,png}           three panels, see the plotting section
%     figure5_qc_report.txt          every number printed below
%     figure5_qc_trial_level.csv     one row per participant x condition x band
%     figure5_qc_trial_level.mat     all of the above plus the trial values
%
%   Usage. Save in code/coupling/checks/, open, press Run. Set RUN_PART2 to
%   false to run Part 1 without the raw data.
%
%   References (as cited, not re-checked against the papers in this file)
%     Fisher z and averaging correlations: Silver, N. C. and Dunlap, W. P.
%       (1987), J. Appl. Psychol. 72(1), 146-148.
%     Summary-statistic random effects: Holmes, A. P. and Friston, K. J.
%       (1998), NeuroImage 7, S754.
%     FDR: Benjamini, Y. and Hochberg, Y. (1995), J. R. Stat. Soc. B 57,
%       289-300 (see common/bh_fdr.m).
%
%   See also RUN_CROSS_CORRELATION, PREPARE_TRIAL_MATRICES, XCORR_PEARSON.
%
%   Part of the KneeExo-EEG analysis code.

clear
clc

%% ---------------------------------------------------------------------------
%  Bootstrap. This file lives in code/coupling/checks/
%  ---------------------------------------------------------------------------
thisFile = mfilename('fullpath');
if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
    thisFile = which('figure5_qc_trial_level');
end
if isempty(thisFile)
    error(['Cannot locate config/. Open figure5_qc_trial_level.m and press ' ...
        'Run, or add <repo>/code/config to the MATLAB path by hand.']);
end
addpath(fullfile(fileparts(fileparts(fileparts(thisFile))), 'config'));

cfg = kneeexo_config();
add_code_paths(cfg);
C = coupling_config(cfg);

%% ---------------------------------------------------------------------------
%  Run-time choices
%  ---------------------------------------------------------------------------
RUN_PART2  = true;   % false runs Part 1 only, from the cached result
MIN_TRIALS = 10;     % a participant x condition cell needs this many trials

outDir = fullfile(C.files.figureDir, 'qc');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end

fid = fopen(fullfile(outDir, 'figure5_qc_report.txt'), 'w');
if fid < 0, fid = []; end
out = @(varargin) emit([1 fid], varargin{:});
cleanupReport = onCleanup(@() close_if_open(fid));

out('Figure 5 QC, cluster %s, written %s\n', strrep(C.cluster, '_', ' '), ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
out('%s\n', repmat('=', 1, 78));

bandNames = fieldnames(C.bands);
condNames = {'Low', 'Medium', 'High'};


%% ===========================================================================
%  PART 1. From the cached Figure 5 result
%  ===========================================================================
fprintf('\nPart 1  Loading the cached Figure 5 result ...\n');
if exist(C.files.precomputed, 'file') ~= 2
    error('figure5_qc:NoCache', ['Cannot find %s. Run run_cross_correlation ' ...
        'once first.'], C.files.precomputed);
end
cached = load(C.files.precomputed, 'res', 'stamp');
res    = cached.res;
out('Cached result built %s\n\n', cached.stamp.written);

lagPct = res.stats.actual.(bandNames{1})(1).lags * res.lagPerSample;
i0     = find(lagPct == 0, 1);

% ---- 1a. three stages of the same correlation, at lag zero ----------------
fprintf('Part 1a Correlation at three levels of averaging ...\n');
out('1a. Correlation of power with tracking error at lag 0\n');
out('%-44s %8s %8s\n', 'level', bandNames{:});

stage = struct();
E = res.waveformAll.error;
for b = 1:numel(bandNames)
    P  = res.waveformAll.(bandNames{b});
    ok = all(isfinite(E), 2) & all(isfinite(P), 2);
    stage.groupCurve(b) = corr_vec(mean(E(ok, :), 1), mean(P(ok, :), 1));
    rs = nan(size(E, 1), 1);
    for s = find(ok).'
        rs(s) = corr_vec(E(s, :), P(s, :));
    end
    stage.perSubject{b}  = rs;
    stage.perSubjMed(b)  = median(rs, 'omitnan');
    stage.meanMode(b)    = mean(arrayfun(@(st) st.groupMean(i0), ...
        res.stats.mean.(bandNames{b})));
    stage.actual(b)      = mean(arrayfun(@(st) st.groupMean(i0), ...
        res.stats.actual.(bandNames{b})));
    stage.residual(b)    = mean(arrayfun(@(st) st.groupMean(i0), ...
        res.stats.residual.(bandNames{b})));
end
out('%-44s %8.2f %8.2f\n', 'group-mean curves (panel a as drawn)', stage.groupCurve);
out('%-44s %8.2f %8.2f\n', 'each participant''s mean waveform, median', stage.perSubjMed);
out('%-44s %8.2f %8.2f\n', '"mean" mode, per condition, then averaged', stage.meanMode);
out('%-44s %8.2f %8.2f\n', 'single trials (panel b heavy line)', stage.actual);
out('%-44s %8.2f %8.2f\n', 'trial-wise residuals (panel b dashed)', stage.residual);
for b = 1:numel(bandNames)
    rs = stage.perSubject{b};
    out('  %s, per participant mean waveform r: range %.2f to %.2f, %d of %d below 0.3\n', ...
        bandNames{b}, min(rs), max(rs), sum(rs < 0.3), sum(isfinite(rs)));
end
out('\n');

% ---- 1a, per participant ---------------------------------------------------
%  r at lag 0 for each participant, conditions averaged. waveform = the
%  participant's mean cyclic waveforms (what panel a averages over), trials =
%  single trials as recorded, resid = trial-wise residuals.
fprintf('Part 1a Per participant ...\n');
out('1a per participant, r at lag 0, conditions averaged\n');
hdr = sprintf('%-8s', 'subject');
for b = 1:numel(bandNames)
    hdr = [hdr, sprintf(' | %-6s %8s %8s %8s', bandNames{b}, 'waveform', 'trials', 'resid')]; %#ok<AGROW>
end
out('%s\n', hdr);
perSubj1 = table(res.subjects(:), 'VariableNames', {'subject'});
for b = 1:numel(bandNames)
    band = bandNames{b};
    perSubj1.([band '_waveform']) = stage.perSubject{b};
    perSubj1.([band '_trials'])   = mean(cell2mat(arrayfun(@(st) ...
        st.subjectMean(:, i0), res.stats.actual.(band), 'UniformOutput', false)), 2);
    perSubj1.([band '_resid'])    = mean(cell2mat(arrayfun(@(st) ...
        st.subjectMean(:, i0), res.stats.residual.(band), 'UniformOutput', false)), 2);
end
for s = 1:height(perSubj1)
    line = sprintf('S%-7d', perSubj1.subject(s));
    for b = 1:numel(bandNames)
        band = bandNames{b};
        line = [line, sprintf(' | %-6s %8.2f %8.2f %8.2f', '', perSubj1.([band '_waveform'])(s), ...
            perSubj1.([band '_trials'])(s), perSubj1.([band '_resid'])(s))]; %#ok<AGROW>
    end
    out('%s\n', strrep(line, 'NaN', '  - '));
end
out('\n');
writetable(perSubj1, fullfile(outDir, 'figure5_qc_part1_per_subject.csv'));

% ---- 1b. single-trial correlation against its own null --------------------
fprintf('Part 1b Single-trial correlation against its own null ...\n');
out('1b. Observed single-trial r at lag 0 against the trial-shuffled null\n');
out('    (the shuffle keeps the cycle, so this null is NOT centred on zero)\n');
out('%-6s %-7s %8s %18s %10s\n', 'band', 'cond', 'r obs', 'null 2.5-97.5%', 'p omnibus');
for b = 1:numel(bandNames)
    for c = 1:numel(C.conditions)
        st = res.stats.actual.(bandNames{b})(c);
        out('%-6s %-7s %8.3f %8.3f to %6.3f %10.3f\n', bandNames{b}, ...
            condNames{c}, st.groupMean(i0), st.nullLo(i0), st.nullHi(i0), st.pOmnibus);
    end
end
out('\n');


%% ===========================================================================
%  PART 2. Trial-level test on cycle-mean values
%  ===========================================================================
T = table();
G = table();
trialVals = struct();

if RUN_PART2

    fprintf('\nPart 2  Loading pairing, warped error and cluster power ...\n');
    in = ensure_coupling_inputs(C, 'needPower', true, ...
        'rebuildPairing', false, 'rebuildError', false);

    fprintf('Part 2  Building the trial matrices (same call as the figure) ...\n');
    data = prepare_trial_matrices(in.pow, in.trk, in.pairing, C.bands, ...
        'aggregate', C.aggregate, 'dropZeroScore', C.dropZeroScore, ...
        'dropOutlierCycles', C.dropOutlierCycles, 'baseline', C.baseline, ...
        'conditions', C.conditions, 'verbose', false);

    if ~isequal(data.nTrials, res.nTrials) && ~isequal(data.nTrials, res.nTrials.')
        warning('figure5_qc:CountsDiffer', ['Trial counts differ from the ' ...
            'cached figure. The figure is older than the current data.']);
    end

    fprintf('Part 2  Recovering trial numbers ...\n');
    trialID = recover_trial_numbers(data, in, C);

    fprintf('Part 2  Correlating cycle-mean values within participant x condition ...\n');
    rows = {};
    nSub = numel(data.subject);
    nCon = numel(C.conditions);
    for b = 1:numel(bandNames)
        band = bandNames{b};
        for s = 1:nSub
            for c = 1:nCon
                Em = data.E{s, c};
                Pm = data.P.(band){s, c};
                n  = size(Em, 1);
                if n < MIN_TRIALS, continue, end

                e  = mean(Em, 2);                          % deg
                pl = mean(Pm, 2);                          % linear power
                pl(pl <= 0) = NaN;
                p  = 10 * log10(pl);                       % dB
                t  = double(trialID{s, c}(:));

                ok = isfinite(e) & isfinite(p);
                e = e(ok); p = p(ok); t = t(ok); n = numel(e);

                rP  = corr_vec(e, p);
                rS  = corr(e, p, 'Type', 'Spearman');
                X   = [ones(n, 1), t];
                rPt = corr_vec(e - X*(X\e), p - X*(X\p));

                rows(end+1, :) = {data.subject(s), C.conditions(c), ...
                    condNames{c}, band, n, rP, rS, rPt}; %#ok<AGROW>

                trialVals.(band){s, c} = [t, e, p];
            end
        end
    end
    T = cell2table(rows, 'VariableNames', {'subject', 'pressure_bar', ...
        'condition', 'band', 'nTrials', 'r_pearson', 'r_spearman', 'r_partial'});

    % ---- group level ------------------------------------------------------
    fprintf('Part 2  Group statistics ...\n');
    measures = {'r_pearson', 'r_spearman', 'r_partial'};
    grows = {};
    for b = 1:numel(bandNames)
        for c = 0:nCon            % 0 = pooled over conditions
            for m = 1:numel(measures)
                Z = fisher_by_subject(T, bandNames{b}, c, C.conditions, measures{m});
                [mr, lo, hi, pt, pw] = group_test(Z);
                if c == 0, cname = 'pooled'; else, cname = condNames{c}; end
                grows(end+1, :) = {bandNames{b}, cname, measures{m}, ...
                    numel(Z), mr, lo, hi, pt, pw}; %#ok<AGROW>
            end
        end
    end
    G = cell2table(grows, 'VariableNames', {'band', 'condition', 'measure', ...
        'nSubjects', 'r_mean', 'ci_lo', 'ci_hi', 'p_ttest', 'p_signrank'});

    % BH over the primary family, 2 bands x 3 conditions, Pearson
    G.q_ttest = nan(height(G), 1);
    for m = 1:numel(measures)
        fam = strcmp(G.measure, measures{m}) & ~strcmp(G.condition, 'pooled');
        G.q_ttest(fam) = bh_fdr(G.p_ttest(fam));
    end

    out('2. Trial-level test, cycle-mean error (deg) vs cycle-mean power (dB)\n');
    out('   one value per trial, r within participant x condition, Fisher z\n');
    out('   averaged over participants, t test and signed-rank test vs 0\n');
    out('   trials per cell %d to %d, participants %d\n\n', ...
        min(T.nTrials), max(T.nTrials), numel(unique(T.subject)));
    for m = 1:numel(measures)
        out('%s\n', measures{m});
        out('%-6s %-8s %3s %7s %16s %8s %8s %8s\n', 'band', 'cond', 'n', ...
            'r', '95% CI', 'p t', 'q t', 'p SR');
        sel = find(strcmp(G.measure, measures{m}));
        for k = sel.'
            out('%-6s %-8s %3d %7.3f %7.3f to %6.3f %8.3f %8s %8.3f\n', ...
                G.band{k}, G.condition{k}, G.nSubjects(k), G.r_mean(k), ...
                G.ci_lo(k), G.ci_hi(k), G.p_ttest(k), num_or_dash(G.q_ttest(k)), ...
                G.p_signrank(k));
        end
        out('\n');
    end

    % Pooled within-cell centred correlation, descriptive only (trials are
    % nested in participants, so no p value is given for it)
    for b = 1:numel(bandNames)
        [ec, pc] = centred_pool(trialVals.(bandNames{b}));
        stage.pooledCentred(b) = corr_vec(ec, pc);
        out('%s, all trials pooled after centring within participant x condition: r = %.3f (N = %d trials, descriptive)\n', ...
            bandNames{b}, stage.pooledCentred(b), numel(ec));
    end
    out('\n');

    % ---- per participant ----------------------------------------------------
    fprintf('Part 2  Per participant table ...\n');
    out('2 per participant, trial-level r (cycle-mean error vs cycle-mean power)\n');
    out('   pooled = tanh of the mean Fisher z over the three conditions\n');
    for b = 1:numel(bandNames)
        band = bandNames{b};
        out('\n%s\n', band);
        out('%-8s', 'subject');
        for c = 1:nCon, out(' | %-6s %4s %6s %6s %6s', condNames{c}, 'n', 'r', 'rho', 'r_tr'); end
        out(' | %-6s %6s %6s %6s\n', 'pooled', 'r', 'rho', 'r_tr');
        for sub = unique(T.subject).'
            out('S%-7d', sub);
            for c = 1:nCon
                k = find(strcmp(T.band, band) & T.subject == sub & ...
                    T.pressure_bar == C.conditions(c), 1);
                if isempty(k)
                    out(' | %-6s %4s %6s %6s %6s', '', '-', '-', '-', '-');
                else
                    out(' | %-6s %4d %6.2f %6.2f %6.2f', '', T.nTrials(k), ...
                        T.r_pearson(k), T.r_spearman(k), T.r_partial(k));
                end
            end
            sel = strcmp(T.band, band) & T.subject == sub;
            pz  = @(v) tanh(mean(atanh(max(min(v, 0.999999), -0.999999))));
            out(' | %-6s %6.2f %6.2f %6.2f\n', '', pz(T.r_pearson(sel)), ...
                pz(T.r_spearman(sel)), pz(T.r_partial(sel)));
        end
        nPos = sum(arrayfun(@(sub) pz_mean(T.r_pearson(strcmp(T.band, band) & ...
            T.subject == sub)) > 0, unique(T.subject)));
        out('pooled Pearson r positive in %d of %d participants\n', ...
            nPos, numel(unique(T.subject)));
    end
    out('\n');

    % ---- per participant scatter, one figure per band -------------------
    fprintf('Part 2  Per participant scatter plots ...\n');
    condCol = cfg_colours(cfg);
    subs = unique(T.subject).';
    nC = ceil(sqrt(numel(subs))); nR = ceil(numel(subs) / nC);
    for b = 1:numel(bandNames)
        band = bandNames{b};
        figS = figure('Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 4.2*nC 3.8*nR]);
        tl = tiledlayout(figS, nR, nC, 'TileSpacing', 'compact', 'Padding', 'compact');
        for sub = subs
            s  = find(data.subject == sub, 1);
            ax = nexttile(tl); hold(ax, 'on');
            lab = strings(1, nCon);
            for c = 1:nCon
                if size(trialVals.(band), 1) < s || size(trialVals.(band), 2) < c || ...
                        isempty(trialVals.(band){s, c})
                    continue
                end
                v = trialVals.(band){s, c};
                plot(ax, v(:, 2), v(:, 3), 'o', 'MarkerSize', 3, ...
                    'Color', condCol(c, :), 'MarkerFaceColor', condCol(c, :));
                q = polyfit(v(:, 2), v(:, 3), 1);
                xx = [min(v(:, 2)) max(v(:, 2))];
                plot(ax, xx, polyval(q, xx), '-', 'Color', condCol(c, :), 'LineWidth', 1);
                k = strcmp(T.band, band) & T.subject == sub & T.pressure_bar == C.conditions(c);
                lab(c) = sprintf('%.2f', T.r_pearson(k));
            end
            title(ax, sprintf('S%d   r = %s', sub, strjoin(lab, ' / ')), ...
                'FontSize', 7, 'FontWeight', 'normal');
            set(ax, 'FontSize', 6); box(ax, 'off');
        end
        xlabel(tl, 'Cycle-mean tracking error (deg)');
        ylabel(tl, sprintf('Cycle-mean %s power (dB)', band));
        title(tl, sprintf('%s, one dot per trial, r for Low / Medium / High', band), ...
            'FontSize', 9);
        exportgraphics(figS, fullfile(outDir, sprintf('figure5_qc_subjects_%s.pdf', band)), ...
            'ContentType', 'vector');
        exportgraphics(figS, fullfile(outDir, sprintf('figure5_qc_subjects_%s.png', band)), ...
            'Resolution', 300);
    end

    writetable(T, fullfile(outDir, 'figure5_qc_trial_level.csv'));
    writetable(G, fullfile(outDir, 'figure5_qc_group.csv'));
end


%% ===========================================================================
%  Figure
%  ===========================================================================
%   a  panel b redrawn with BOTH nulls: the residual null (as in Figure 5) and
%      the single-trial null that the heavy line should be read against. The
%      single-trial null is shown as the mean of the per-condition envelopes.
%   b  per participant r of the trial-level test, pooled over conditions,
%      with the group mean and its 95% CI (Part 2 only)
%   c  all trials, centred within participant x condition, error against
%      power, one colour per band (Part 2 only)
fprintf('\nDrawing the QC figure ...\n');
col = [0.80 0.33 0.10; 0.13 0.47 0.71];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 24 8]);
nPan = 1 + 2*RUN_PART2;

ax = subplot(1, nPan, 1); hold(ax, 'on');
for b = 1:numel(bandNames)
    sa = res.stats.actual.(bandNames{b});
    sr = res.stats.residual.(bandNames{b});
    lo = mean(vertcat(sa.nullLo), 1); hi = mean(vertcat(sa.nullHi), 1);
    fill(ax, [lagPct fliplr(lagPct)], [lo fliplr(hi)], col(b, :), ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none');
    lo = mean(vertcat(sr.nullLo), 1); hi = mean(vertcat(sr.nullHi), 1);
    fill(ax, [lagPct fliplr(lagPct)], [lo fliplr(hi)], [0.6 0.6 0.6], ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none');
    plot(ax, lagPct, mean(vertcat(sa.groupMean), 1), '-', 'Color', col(b, :), 'LineWidth', 1.8);
    plot(ax, lagPct, mean(vertcat(sr.groupMean), 1), '--', 'Color', col(b, :), 'LineWidth', 1.1);
end
yline(ax, 0, ':'); xline(ax, 0, ':');
xlabel(ax, 'Lag (% of cycle), + power follows error'); ylabel(ax, 'r');
title(ax, 'a  Single trials vs their own null');
text(ax, 0.02, 0.97, {'coloured band: single-trial null', 'grey band: residual null'}, ...
    'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 7);
box(ax, 'off');

if RUN_PART2
    ax = subplot(1, nPan, 2); hold(ax, 'on');
    for b = 1:numel(bandNames)
        Z  = fisher_by_subject(T, bandNames{b}, 0, C.conditions, 'r_pearson');
        x  = b + 0.12*randn(numel(Z), 1);
        plot(ax, x, tanh(Z), 'o', 'Color', col(b, :), 'MarkerSize', 4);
        k  = strcmp(G.band, bandNames{b}) & strcmp(G.condition, 'pooled') & ...
             strcmp(G.measure, 'r_pearson');
        errorbar(ax, b + 0.35, G.r_mean(k), G.r_mean(k) - G.ci_lo(k), ...
            G.ci_hi(k) - G.r_mean(k), 's', 'Color', 'k', 'MarkerFaceColor', col(b, :));
    end
    yline(ax, 0, ':');
    set(ax, 'XTick', 1:numel(bandNames), 'XTickLabel', bandNames, 'XLim', [0.4 numel(bandNames)+0.7]);
    ylabel(ax, 'r, cycle-mean error vs power');
    title(ax, 'b  Trial-level r per participant');
    box(ax, 'off');

    ax = subplot(1, nPan, 3); hold(ax, 'on');
    for b = 1:numel(bandNames)
        [ec, pc] = centred_pool(trialVals.(bandNames{b}));
        plot(ax, ec, pc, '.', 'Color', [col(b, :) 0.35], 'MarkerSize', 5);
    end
    xlabel(ax, 'Cycle-mean error, centred (deg)');
    ylabel(ax, 'Cycle-mean power, centred (dB)');
    title(ax, 'c  All trials, centred per cell');
    legend(ax, compose('%s r = %.2f', string(bandNames), stage.pooledCentred(:)), ...
        'Location', 'best', 'Box', 'off');
    box(ax, 'off');
end

exportgraphics(fig, fullfile(outDir, 'figure5_qc.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, 'figure5_qc.png'), 'Resolution', 300);

save(fullfile(outDir, 'figure5_qc_trial_level.mat'), 'stage', 'T', 'G', ...
    'trialVals', 'C', '-v7');
fprintf('Outputs written to %s\nDone.\n', outDir);


%% ===========================================================================
%  Local functions
%  ===========================================================================

function trialID = recover_trial_numbers(data, in, C)
%RECOVER_TRIAL_NUMBERS  Raw trial number of every row of data.E, checked.
%   PREPARE_TRIAL_MATRICES does not return them, so they are rebuilt with the
%   same selection it applies and checked against its row counts.
trialID = cell(size(data.E));
for s = 1:numel(data.subject)
    if isempty(in.pow.power{s}), continue, end
    sub   = data.subject(s);
    iPair = find([in.pairing.subject] == sub, 1);
    iTrk  = find([in.trk.subject] == sub, 1);
    [~, row] = ismember(in.pairing(iPair).pairs, in.trk(iTrk).trialEpoch, 'rows');
    tr    = in.trk(iTrk).trialEpoch(row, 1);
    press = in.trk(iTrk).pressure(row);
    score = in.trk(iTrk).score(row);
    if C.dropOutlierCycles
        keep = ~in.trk(iTrk).flagOutlier(row);
        tr = tr(keep); press = press(keep); score = score(keep);
    end
    if strcmp(C.aggregate, 'trial')
        [tr, iFirst] = unique(tr, 'stable');
        press = press(iFirst); score = score(iFirst);
    end
    if C.dropZeroScore
        alive = score ~= 0; tr = tr(alive); press = press(alive);
    end
    for c = 1:numel(C.conditions)
        trialID{s, c} = tr(press == C.conditions(c));
        if numel(trialID{s, c}) ~= size(data.E{s, c}, 1)
            error('figure5_qc:CountMismatch', ...
                'Participant %d, pressure %g: %d trial numbers for %d rows.', ...
                sub, C.conditions(c), numel(trialID{s, c}), size(data.E{s, c}, 1));
        end
    end
end
end

function Z = fisher_by_subject(T, band, c, conds, measure)
%FISHER_BY_SUBJECT  One Fisher z per participant; c = 0 averages conditions.
sel = strcmp(T.band, band);
if c > 0, sel = sel & T.pressure_bar == conds(c); end
subs = unique(T.subject(sel));
Z = nan(numel(subs), 1);
for k = 1:numel(subs)
    r = T.(measure)(sel & T.subject == subs(k));
    Z(k) = mean(atanh(max(min(r, 0.999999), -0.999999)), 'omitnan');
end
Z = Z(isfinite(Z));
end

function [mr, lo, hi, pt, pw] = group_test(Z)
%GROUP_TEST  Mean r with 95% CI from the t distribution on Fisher z.
n  = numel(Z);
m  = mean(Z); se = std(Z) / sqrt(n);
tc = tinv(0.975, n - 1);
mr = tanh(m); lo = tanh(m - tc*se); hi = tanh(m + tc*se);
[~, pt] = ttest(Z);
pw = signrank(Z);
end

function [ec, pc] = centred_pool(cellVals)
%CENTRED_POOL  Stack all trials after centring each participant x condition.
ec = []; pc = [];
for k = 1:numel(cellVals)
    v = cellVals{k};
    if isempty(v), continue, end
    ec = [ec; v(:, 2) - mean(v(:, 2))]; %#ok<AGROW>
    pc = [pc; v(:, 3) - mean(v(:, 3))]; %#ok<AGROW>
end
end

function r = pz_mean(v)
%PZ_MEAN  Average correlations through Fisher z.
r = tanh(mean(atanh(max(min(v, 0.999999), -0.999999))));
end

function col = cfg_colours(cfg)
%CFG_COLOURS  The manuscript pressure colours, with a fallback.
if isfield(cfg, 'colors') && all(isfield(cfg.colors, {'P1', 'P3', 'P6'}))
    try
        col = double([cfg.colors.P1(:).'; cfg.colors.P3(:).'; cfg.colors.P6(:).']);
        if size(col, 2) ~= 3, error('not rgb'); end
        if max(col(:)) > 1, col = col / 255; end
    catch
        col = [0.40 0.65 0.85; 0.95 0.60 0.20; 0.75 0.15 0.15];
    end
else
    col = [0.40 0.65 0.85; 0.95 0.60 0.20; 0.75 0.15 0.15];
end
end

function r = corr_vec(a, b)
%CORR_VEC  Pearson r of two vectors.
a = a(:) - mean(a(:)); b = b(:) - mean(b(:));
r = sum(a .* b) / sqrt(sum(a.^2) * sum(b.^2));
end

function s = num_or_dash(x)
if isnan(x), s = '-'; else, s = sprintf('%.3f', x); end
end

function emit(fids, varargin)
for f = fids
    if ~isempty(f), fprintf(f, varargin{:}); end
end
end

function close_if_open(fid)
if ~isempty(fid) && fid > 0, fclose(fid); end
end
