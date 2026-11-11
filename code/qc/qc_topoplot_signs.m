function T = qc_topoplot_signs(clusterNames)
% QC_TOPOPLOT_SIGNS  Per-participant scalp maps of the analysed ICs, before
% any sign alignment, for the cluster-mean topoplots in Figures 3 and 4.
%
%   qc_topoplot_signs                       % both sensorimotor clusters
%   qc_topoplot_signs({'Left_Parieto_Occipital','Right_Parieto_Occipital'})
%   T = qc_topoplot_signs(...)              % also return the table
%
% For each cluster it uses exactly the (subject, IC) pairs the figure uses
% (s.subjects / s.ICs from the saved *_ersp_qc_results.mat), takes each
% IC's scalp projection (its column of EEG.icawinv) and reports:
%   norm    the map's L2 norm, and its share of the summed norms, i.e. how
%           much it weighs in the (unnormalised) cluster mean
%   cos_ref cosine similarity (uncentred) with the reference map, the
%           largest-norm map, as in embed_cluster_topoplot
%   flip    true if the figure's alignment flips this map's sign, i.e.
%           cos_ref < 0 (polarity_aligned_mean's dot-product rule)
%   r_ref   Pearson correlation with the reference: how similar the
%           spatial PATTERN is, independent of sign convention
% One figure per cluster is written to figures/QC_topoplots/: every map as
% ICA returned it, the flip marked in the panel title, and the aligned
% cluster mean in the last panel, as drawn in the paper figure.

    if nargin < 1 || isempty(clusterNames)
        clusterNames = {'Left_Prim_Motor', 'Right_Prim_Motor'};
    end

    thisFile = mfilename('fullpath');
    if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
        thisFile = which('qc_topoplot_signs');
    end
    addpath(fullfile(fileparts(fileparts(thisFile)), 'config'));
    cfg = kneeexo_config();
    add_code_paths(cfg);
    p = ersp_params();
    if ~exist('pop_loadstudy', 'file')
        if ~isempty(cfg.eeglab), addpath(cfg.eeglab); end
        if ~exist('eeglab', 'file')
            error('qc_topoplot_signs:NoEEGLAB', ...
                'EEGLAB is not on the path. Add it, or set local.eeglab in config/local_paths.m.');
        end
        fprintf('Starting EEGLAB (nogui)\n');
        eeglab nogui;
    end

    outDir = fullfile(cfg.figures, 'QC_topoplots');
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    T = table();
    for ci = 1:numel(clusterNames)
        name = clusterNames{ci};
        fprintf('\n=== %s ===\n', name);
        fprintf('  Loading saved results and .study\n');
        R = load(fullfile(cfg.figures, 'ERSP_QC', [name '_ersp_qc_results.mat']), 's');
        s = R.s;
        [STUDY, ALLEEG] = pop_loadstudy('filename', [name '.study'], ...
            'filepath', fullfile(cfg.studyEpoched, 'multiple_clustering', name));

        n = numel(s.subjects);
        maps = []; chanlocs = []; keep = false(n,1);
        for si = 1:n
            ds = find_dataset(STUDY, sprintf('S%d', s.subjects(si)));
            if isnan(ds), continue, end
            w = ALLEEG(ds).icawinv(:, s.ICs(si));
            if isempty(chanlocs), chanlocs = ALLEEG(ds).chanlocs; end
            if ~isempty(maps) && numel(w) ~= size(maps,1)
                warning('qc_topoplot_signs:Montage', 'S%d has a different montage; skipped.', s.subjects(si));
                continue
            end
            maps = [maps, w(:)]; %#ok<AGROW>
            keep(si) = true;
        end
        subs = s.subjects(keep); ics = s.ICs(keep); m = size(maps, 2);

        nrm = sqrt(sum(maps.^2, 1))';
        [~, refIdx] = max(nrm);
        ref  = maps(:, refIdx);
        cosr = (maps' * ref) ./ (nrm * norm(ref));
        flip = cosr < 0;        % polarity_aligned_mean: dot(map, ref) < 0
        r    = corr(maps, ref);
        aligned = maps .* (1 - 2*flip');
        meanMap = mean(aligned, 2);

        fprintf('  %-5s %-4s %8s %8s %7s  %s\n', 'subj', 'IC', 'norm', 'cos_ref', 'r_ref', 'flip');
        for k = 1:m
            tag = ''; if k == refIdx, tag = ' (reference)'; end
            fprintf('  S%-4d %-4d %8.2f %+8.2f %+7.2f  %d%s\n', subs(k), ics(k), ...
                nrm(k), cosr(k), r(k), flip(k), tag);
        end
        fprintf('  %d of %d maps flipped; |r_ref| < 0.5 for %d maps\n', ...
            sum(flip), m, sum(abs(r) < 0.5));

        T = [T; table(repmat(string(name), m, 1), subs(:), ics(:), nrm, ...
            cosr, r, flip, 'VariableNames', ...
            {'cluster','subject','IC','norm','cos_ref','r_ref','flip'})]; %#ok<AGROW>

        % --- figure: raw maps, then the aligned mean ---------------------
        nCol = 5; nRow = ceil((m + 1) / nCol);
        fig = figure('Color', 'w', 'Name', ['QC topoplots: ' name], ...
            'Units', 'centimeters', 'Position', [2 2 3.6*nCol 4.0*nRow + 1.2]);
        colormap(fig, ersp_colormap());
        tl = tiledlayout(fig, nRow, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
        for k = 1:m
            nexttile(tl);
            topoplot(maps(:, k), chanlocs, 'electrodes', 'off', 'headrad', p.plot.topoHeadRad);
            col = [0 0 0]; lbl = sprintf('S%d IC%d', subs(k), ics(k));
            if k == refIdx, lbl = [lbl ' (ref)']; end
            if flip(k), col = [0.8 0 0]; lbl = [lbl ' FLIP']; end
            title(sprintf('%s\ncos = %+.2f, r = %+.2f', lbl, cosr(k), r(k)), ...
                'Color', col, 'FontSize', 7, 'FontWeight', 'normal');
        end
        nexttile(tl);
        topoplot(meanMap, chanlocs, 'electrodes', 'off', 'headrad', p.plot.topoHeadRad);
        title(sprintf('Aligned mean\n(as in the figure)'), 'FontSize', 7, 'FontWeight', 'bold');
        title(tl, sprintf(['%s: maps as returned by ICA\n' ...
            'red = sign flipped for the mean; cos/r = cosine/correlation with the reference'], ...
            strrep(name, '_', ' ')), 'FontSize', 8);
        set(findall(fig, 'Type', 'axes'), 'Color', 'none');
        set(fig, 'Color', 'w');

        out = fullfile(outDir, ['qc_topoplots_' name]);
        exportgraphics(fig, [out '.png'], 'Resolution', 300);
        exportgraphics(fig, [out '.pdf'], 'ContentType', 'vector');
        fprintf('  Saved %s.png/.pdf\n', out);
    end
    writetable(T, fullfile(outDir, 'qc_topoplot_signs.csv'));
    fprintf('\nTable saved to %s\n', fullfile(outDir, 'qc_topoplot_signs.csv'));
end

function ds = find_dataset(STUDY, subjName)
    ds = NaN;
    for k = 1:numel(STUDY.datasetinfo)
        if strcmpi(STUDY.datasetinfo(k).subject, subjName)
            ds = k; return
        end
    end
end
