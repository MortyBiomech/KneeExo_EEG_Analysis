function v = qc_tracking_error(cfg)
% QC_TRACKING_ERROR  Tracking-error numbers in Results (Behaviour):
% condition means and SDs, RM-ANOVA, Holm-corrected paired t tests, and
% the cycle-wise cluster-based permutation test.
%
% Written independently of run_results_behaviour.m (it shares only the
% input files and cluster_perm_1d.m), so agreement between the two is a
% real cross-check. Reads the shipped copies in data/derived/.

    LEVELS = [1 3 6];

    %% Subject-level condition means
    fprintf('  Loading behaviour_table.mat\n');
    S = load(fullfile(cfg.derived, 'behaviour_table.mat'), 'T');
    T = S.T;
    subs = unique(T.SubjectID);
    Q = nan(numel(subs), 3);
    for i = 1:numel(subs)
        for c = 1:3
            sel = T.SubjectID == subs(i) & T.Pressure == LEVELS(c);
            Q(i,c) = mean(T.Error(sel), 'omitnan');
        end
    end
    Q = Q(all(~isnan(Q), 2), :);
    n = size(Q, 1);
    fprintf('  %d trials, %d participants\n', height(T), n);

    v.n_trials   = height(T);
    v.n_subjects = n;
    m = mean(Q); s = std(Q);
    v.mean_low  = m(1); v.sd_low  = s(1);
    v.mean_med  = m(2); v.sd_med  = s(2);
    v.mean_high = m(3); v.sd_high = s(3);
    fprintf('  Means %.3f %.3f %.3f, SD %.3f %.3f %.3f\n', m, s);

    %% One-way repeated-measures ANOVA
    fprintf('  RM-ANOVA\n');
    tbl    = array2table(Q, 'VariableNames', {'Low','Medium','High'});
    within = table(categorical({'Low';'Medium';'High'}), 'VariableNames', {'Pressure'});
    rm  = fitrm(tbl, 'Low-High ~ 1', 'WithinDesign', within);
    ra  = ranova(rm, 'WithinModel', 'Pressure');
    r   = find(contains(ra.Properties.RowNames, ':Pressure'), 1);
    v.anova_df1 = ra.DF(r);
    v.anova_df2 = ra.DF(r+1);
    v.anova_F   = ra.F(r);
    v.anova_p   = ra.pValue(r);
    mau = mauchly(rm);
    v.mauchly_p = mau.pValue(1);
    fprintf('  F(%d,%d) = %.3f, p = %.4f, Mauchly p = %.3f\n', ...
        v.anova_df1, v.anova_df2, v.anova_F, v.anova_p, v.mauchly_p);

    %% Paired t tests, Holm-corrected (pairs: L-M, L-H, M-H)
    fprintf('  Pairwise t tests, Holm\n');
    pairs = [1 2; 1 3; 2 3];
    pRaw = nan(3,1); dz = nan(3,1);
    for k = 1:3
        d = Q(:,pairs(k,2)) - Q(:,pairs(k,1));
        [~, pRaw(k)] = ttest(d);
        dz(k) = mean(d) / std(d);
    end
    pHolm = holm(pRaw);
    names = {'low_med','low_high','med_high'};
    for k = 1:3
        v.(['p_raw_'  names{k}]) = pRaw(k);
        v.(['p_holm_' names{k}]) = pHolm(k);
        v.(['dz_'     names{k}]) = dz(k);
        fprintf('    %-9s dz = %+.2f, p_raw = %.4f, p_Holm = %.4f\n', ...
            names{k}, dz(k), pRaw(k), pHolm(k));
    end
    v.n_high_gt_low = sum(Q(:,3) > Q(:,1));
    fprintf('  Higher under High than Low in %d of %d\n', v.n_high_gt_low, n);

    %% Cycle-wise cluster-based permutation test
    fprintf('  Cluster permutation on trkCurves (figure2_precomputed.mat)\n');
    P = load(fullfile(cfg.derived, 'figure2_precomputed.mat'), 'trkCurves', 'settings');
    rng(P.settings.rngSeed);
    cl = cluster_perm_1d(P.trkCurves, P.settings.nPerm, P.settings.clustAlpha);
    disp(cl);
    v.cluster_start_pct = cl.StartPct(1);   % sorted by mass, largest first
    v.cluster_end_pct   = cl.EndPct(1);
    v.cluster_p         = cl.p(1);
    fprintf('  Largest cluster %.0f-%.0f%%, p = %.4g (%d permutations)\n', ...
        v.cluster_start_pct, v.cluster_end_pct, v.cluster_p, P.settings.nPerm);
end

function ph = holm(p)
    [ps, ord] = sort(p(:));
    k  = numel(ps);
    ph = nan(k,1);
    ph(ord) = min(cummax(ps .* (k:-1:1)'), 1);
end
