function data = load_cluster_pair_data(cfg, p, clusterStudyNames, varargin)
% LOAD_CLUSTER_PAIR_DATA  Load everything one left/right cluster pair needs.
%
%   DATA = LOAD_CLUSTER_PAIR_DATA(CFG, P, CLUSTERSTUDYNAMES)
%   DATA = LOAD_CLUSTER_PAIR_DATA(..., 'recompute', true)
%
% CLUSTERSTUDYNAMES is a cell array of .study base names, in the order
% they should be stacked in the figure, e.g.
%   {'Left_Prim_Motor', 'Right_Prim_Motor'}          (Figure 3)
%   {'Left_Parieto_Occipital', 'Right_Parieto_Occipital'}   (Figure 4)
%
% Shared by Figure 3 and Figure 4 so both pairs are loaded, tested and
% band-analysed by exactly the same code path -- see the note in
% PLOT_CLUSTER_PAIR_FIGURE on why those two figures must not diverge.
%
% Loads the saved QC'd ERSP results (assemble_cluster_results.m output,
% via run_ersp_stats.m) and each cluster's own .study file (giving
% STUDY/ALLEEG, needed by std_dipplot/std_topoplot) for both primary
% motor clusters.
%
% Call this ONCE per MATLAB session and keep DATA in the workspace.
% Loading a .study file pulls in its ALLEEG (the actual EEG data), and
% the band-power cluster permutation test (COMPUTE_BAND_STATS, below)
% runs several thousand permutations per band -- both slow.
% PLOT_CLUSTER_PAIR_FIGURE takes DATA as an argument precisely so it
% can be re-run as many times as you like while iterating on the
% figure's layout, without paying either cost again. If you find
% yourself reloading this often across MATLAB restarts, a
% RESULTS_BEHAVIOUR.m-style disk cache (its RECOMPUTE_CLUSTERS /
% CLUSTER_CACHE pattern) would drop straight into COMPUTE_BAND_STATS --
% not added here since within one session this function already is that
% cache.
%
%   DATA(i).studyName   'Left_Prim_Motor' / 'Right_Prim_Motor'
%   DATA(i).s            saved QC'd ERSP + stats struct for this cluster
%   DATA(i).STUDY        loaded STUDY for this cluster's .study file
%   DATA(i).ALLEEG       loaded ALLEEG for this cluster's .study file
%   DATA(i).clusterIdx   STUDY.etc.bemobil.clustering.cluster_ROI_index
%   DATA(i).bandStats    1 x numel(p.plot.bandNames) struct, from
%                        COMPUTE_BAND_STATS below: .name, .eta2p,
%                        .clust, .groupMean, .groupSEM
%
% DISK CACHE (added 13 Nov 2026). Loading the .study files pulls every
% participant's EEG into ALLEEG, but the figure only reads the STUDY
% bookkeeping and, from ALLEEG, each dataset's dipfit model, icawinv and
% chanlocs. The first call therefore saves DATA with only those fields
% (SLIM_ALLEEG, SLIM_STUDY below) to
%   data/derived/cluster_pair_<names>.mat
% and later calls load that file in seconds. The cache is rebuilt
% automatically when a results file or .study file is newer than the
% cache, or when the band-statistics settings (p.bandStats,
% p.plot.bandEdges, p.plot.bandNames) differ from those it was built
% with. Pass 'recompute', true to rebuild it regardless.

    opts = struct('recompute', false);
    for k = 1:2:numel(varargin)
        opts.(lower(varargin{k})) = varargin{k + 1};
    end

    resultsPath = fullfile(cfg.figures, 'ERSP_QC');
    studyPath   = fullfile(cfg.studyEpoched, 'multiple_clustering');
    cacheFile   = fullfile(cfg.derived, ...
        ['cluster_pair_' strjoin(clusterStudyNames, '_') '.mat']);

    % What the cached numbers depend on
    key.format    = 2;   % bump when the cached content changes (2: slim ALLEEG and STUDY)
    key.bandStats = p.bandStats;
    key.bandEdges = p.plot.bandEdges;
    key.bandNames = p.plot.bandNames;
    inputFiles = cell(1, 2 * numel(clusterStudyNames));
    for bi = 1:numel(clusterStudyNames)
        studyName = clusterStudyNames{bi};
        inputFiles{2*bi - 1} = fullfile(resultsPath, [studyName '_ersp_qc_results.mat']);
        inputFiles{2*bi}     = fullfile(studyPath, studyName, [studyName '.study']);
    end

    if ~opts.recompute && cache_is_valid(cacheFile, inputFiles, key)
        fprintf('Loading the cached cluster data from %s\n', cacheFile);
        c = load(cacheFile, 'data');
        data = c.data;
        return
    end

    data = struct('studyName', {}, 's', {}, 'STUDY', {}, 'ALLEEG', {}, ...
        'clusterIdx', {}, 'bandStats', {});
    for bi = 1:numel(clusterStudyNames)
        studyName = clusterStudyNames{bi};
        fprintf('Loading %s (results + .study)...\n', studyName);

        resultFile = inputFiles{2*bi - 1};
        if ~isfile(resultFile)
            error('load_cluster_pair_data:MissingResults', ...
                ['No QC results at %s. Run run_ersp_stats.m for the ' ...
                 '%s ROI first -- this function only loads what that ' ...
                 'pipeline already wrote, it does not compute it.'], ...
                resultFile, studyName);
        end
        loaded = load(resultFile, 's');

        [STUDY, ALLEEG] = pop_loadstudy('filename', [studyName '.study'], ...
            'filepath', fullfile(studyPath, studyName));

        fprintf('  Running band-power cluster permutation (%d bands, %d perms each)...\n', ...
            numel(p.plot.bandNames), p.bandStats.nPerm);
        bandStats = compute_band_stats(loaded.s, p);

        data(bi).studyName  = studyName;
        data(bi).s          = loaded.s;
        data(bi).STUDY      = slim_study(STUDY);
        data(bi).ALLEEG     = slim_alleeg(ALLEEG);
        data(bi).clusterIdx = STUDY.etc.bemobil.clustering.cluster_ROI_index;
        data(bi).bandStats  = bandStats;
    end

    if ~isfolder(cfg.derived), mkdir(cfg.derived); end
    builtAt = char(datetime('now'));
    save(cacheFile, 'data', 'key', 'builtAt', '-v7.3');
    fprintf('Cluster data cached to %s\n', cacheFile);
end

function tf = cache_is_valid(cacheFile, inputFiles, key)
% True when the cache exists, is newer than every input file, and was
% built with the same band-statistics settings.
    tf = false;
    if ~isfile(cacheFile), return; end
    cacheTime = dir(cacheFile).datenum;
    for k = 1:numel(inputFiles)
        d = dir(inputFiles{k});
        if isempty(d) || d.datenum > cacheTime
            fprintf('Cache out of date (%s is newer); rebuilding.\n', inputFiles{k});
            return
        end
    end
    c = load(cacheFile, 'key');
    if ~isfield(c, 'key') || ~isequaln(c.key, key)
        fprintf('Band-statistics settings changed since the cache was built; rebuilding.\n');
        return
    end
    tf = true;
end

function out = slim_alleeg(ALLEEG)
% Keep only what the figure reads from each dataset: the dipole fits, the
% scalp projections and the channel locations. A first version kept every
% field except .data and .icaact, and the cache came out at 3.4 GB (the
% epoch, event and etc fields), so this keeps a whitelist instead.
    keep = {'setname', 'filename', 'filepath', 'subject', 'nbchan', ...
            'chanlocs', 'chaninfo', 'icawinv', 'icachansind', 'dipfit'};
    keep = keep(isfield(ALLEEG, keep));
    out = struct();
    for k = 1:numel(ALLEEG)
        for f = keep
            out(k).(f{1}) = ALLEEG(k).(f{1});
        end
    end
end

function STUDY = slim_study(STUDY)
% The figure reads STUDY.datasetinfo and the cluster bookkeeping (sets,
% comps, dipole centroid). Measures cached inside STUDY (ERSP, spectra,
% ERPs, scalp maps) are dropped.
    if isfield(STUDY, 'cache'), STUDY.cache = []; end
    if isfield(STUDY, 'changrp'), STUDY.changrp = []; end
    if isfield(STUDY, 'cluster')
        big = fieldnames(STUDY.cluster);
        big = big(~cellfun(@isempty, regexp(big, '^(ersp|itc|spec|erp|topo|dipoles)', 'once')));
        STUDY.cluster = rmfield(STUDY.cluster, big);
    end
end
