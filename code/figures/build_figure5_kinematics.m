function K = build_figure5_kinematics(D, C, cfg, axisInfo, varargin)
%BUILD_FIGURE5_KINEMATICS  Knee kinematics, EMG envelopes and the component's
%   slow waveform for exactly the cycles of the Figure 5 cycle cache.
%
%   K = BUILD_FIGURE5_KINEMATICS(D, C, cfg, axisInfo, 'Name', value, ...)
%
%   D is the struct array of the Figure 5 cycle cache (one element per
%   participant, fields subject, cond, trial, err, ...). Each cycle is found
%   in the warped tracking table (C.files.error) through its error waveform,
%   which gives the raw trial and epoch; the kinematics are then read from
%   Epochs_FlextoFlex_based.mat and warped to the same cycle axis.
%
%   K(si) is aligned row by row with D(si) and holds
%     trialEpoch  [n x 2]  raw trial and epoch
%     ang         [n x nT] knee angle, deg, flexion positive
%     spd         [n x nT] knee speed, |angular velocity|, deg/s
%     tgt, tspd   [n x nT] target angle and target speed
%     emgM        [n x nT x nMuscles] EMG envelopes in the order of cfg.muscles
%     emg         [n x nT] mean of the four muscles
%     emgExt      [n x nT] mean of the knee extensors (vastus medialis, rectus femoris)
%     emgFlx      [n x nT] mean of the knee flexors (gastrocnemius, biceps femoris)
%     slow        [n x nT] the cluster component low-passed below SlowCutoffHz
%     durationMs, peakSpeed, score   [n x 1] per cycle (score of the trial)
%     ic, muscles, extIdx, flxIdx
%   EMG rows are NaN for participants without EMG (cfg.subjectsEMG).
%
%   Options
%     'TransPct'      50   flexion to extension transition on the cycle axis
%     'SlowCutoffHz'  4    cut-off of the slow waveform
%     'CacheFile'     ''   .mat file to read K from and write K to
%     'UseCache'      true
%
%   Part of the KneeExo-EEG analysis code.

ip = inputParser;
ip.addParameter('TransPct', 50);
ip.addParameter('SlowCutoffHz', 4);
ip.addParameter('CacheFile', '');
ip.addParameter('UseCache', true);
ip.parse(varargin{:});
o = ip.Results;

pct = axisInfo.pct(:).';
nP  = numel(D);

% ---- cache -------------------------------------------------------------------
if o.UseCache && ~isempty(o.CacheFile) && exist(o.CacheFile, 'file') == 2
    kk = load(o.CacheFile, 'K');
    if numel(kk.K) == nP && all([kk.K.subject] == [D.subject]) && isfield(kk.K, 'emgM') && ...
            all(arrayfun(@(a, b) size(a.err, 1) == size(b.ang, 1), D, kk.K))
        fprintf('          Using cached kinematics %s\n', o.CacheFile);
        K = kk.K;
        if ~isfield(K, 'emgExt')                      % older cache: groups derived from emgM
            extIdx = find(contains(cfg.muscles, {'Vastus', 'Rectus'}));
            flxIdx = find(contains(cfg.muscles, {'Biceps', 'Gastro'}));
            for si = 1:nP
                K(si).emgExt = mean(K(si).emgM(:, :, extIdx), 3);
                K(si).emgFlx = mean(K(si).emgM(:, :, flxIdx), 3);
                K(si).muscles = cfg.muscles; K(si).extIdx = extIdx; K(si).flxIdx = flxIdx;
            end
        end
        return
    end
end

% ---- build -------------------------------------------------------------------
loaded = load(C.clusterICFile, 'SUBJECTS_ICS');
entry  = loaded.SUBJECTS_ICS{strcmp(loaded.SUBJECTS_ICS(:, 1), C.cluster), 2};
subjIC = C.subjects(entry.Subjects(:)); icsIC = double(entry.ICs(:));
trkAll = load(C.files.error, 'trk'); trkAll = trkAll.trk;
muscles = cfg.muscles;
extIdx  = find(contains(muscles, {'Vastus', 'Rectus'}));
flxIdx  = find(contains(muscles, {'Biceps', 'Gastro'}));
nT = numel(pct);
Kc = cell(1, nP);
for si = 1:nP
    sub = D(si).subject;
    fprintf('          S%d ... ', sub);
    iT  = find([trkAll.subject] == sub, 1);
    [tf, loc] = ismembertol(D(si).err, trkAll(iT).error, 1e-6, 'ByRows', true);
    if ~all(tf) || numel(unique(loc)) ~= numel(loc)
        error('S%d: could not match every cycle of the Figure 5 cache to the tracking table.', sub);
    end
    te = trkAll(iT).trialEpoch(loc, :);
    subDir = fullfile(C.paths.epochs, sprintf('sub-%d', sub));
    ep = load(fullfile(subDir, 'Epochs_FlextoFlex_based.mat'), 'Epochs_FlextoFlex_based');
    EP = ep.Epochs_FlextoFlex_based; clear ep
    ti = load(fullfile(subDir, 'Trials_Info.mat'), 'Trials_Info'); TI = ti.Trials_Info;
    ic = icsIC(subjIC == sub);
    n = size(te, 1);
    S = struct('subject', sub, 'trialEpoch', te, ...
        'ang', nan(n, nT), 'spd', nan(n, nT), 'tgt', nan(n, nT), 'tspd', nan(n, nT), ...
        'emg', nan(n, nT), 'emgM', nan(n, nT, numel(muscles)), 'emgExt', nan(n, nT), ...
        'emgFlx', nan(n, nT), 'slow', nan(n, nT), 'durationMs', nan(n, 1), ...
        'peakSpeed', nan(n, 1), 'score', nan(n, 1), 'ic', ic, 'muscles', {muscles}, ...
        'extIdx', extIdx, 'flxIdx', flxIdx);
    hasEMG = ismember(sub, cfg.subjectsEMG);
    lastTrial = -1;
    for r = 1:n
        trial = te(r, 1); e = te(r, 2);
        X = EP{trial}.EXP_stream;
        if trial ~= lastTrial
            ev = TI{trial}.Events.EXP_stream;
            startIdx = double(ev.flextoflex_start_indx(:)); transIdx = double(ev.extension_start_indx(:));
            if hasEMG
                mIdx = cellfun(@(m) find(strcmp(EP{trial}.General.Muscles_Names, m), 1), muscles);
            end
            lastTrial = trial;
        end
        S.score(r) = TI{trial}.General.Score;
        t = double(X.Times{e}(:)).';                             % s
        iTrans = transIdx(e) - startIdx(e) + 1;
        if iTrans <= 1 || iTrans >= numel(t), continue, end
        tS = t(1); tTr = t(iTrans); tE = t(end);
        ang = -double(X.Encoder_angle{e}(:)).';                   % flexion positive
        tgt = -double(X.Ref_angle{e}(:)).';
        spd = abs(gradient(ang, t));                              % deg/s
        tsp = abs(gradient(tgt, t));
        ph  = phase_of(t, tS, tTr, tE, o.TransPct);
        S.ang(r, :)  = interp1(ph, ang, pct, 'linear', 'extrap');
        S.spd(r, :)  = interp1(ph, spd, pct, 'linear', 'extrap');
        S.tgt(r, :)  = interp1(ph, tgt, pct, 'linear', 'extrap');
        S.tspd(r, :) = interp1(ph, tsp, pct, 'linear', 'extrap');
        S.durationMs(r) = 1000 * (tE - tS);
        S.peakSpeed(r)  = max(spd);
        if hasEMG
            M = EP{trial}.EMG_stream;
            tm = double(M.Times{e}(:)).';
            envM = double(M.Sensors_Preprocessed{e}(mIdx, :));          % muscles x samples
            phm = phase_of(tm, tS, tTr, tE, o.TransPct);
            ok = isfinite(phm) & phm >= 0 & phm <= 100;
            if sum(ok) > 10
                for mi = 1:numel(muscles)
                    S.emgM(r, :, mi) = interp1(phm(ok), envM(mi, ok), pct, 'linear', 'extrap');
                end
                S.emg(r, :)    = mean(S.emgM(r, :, :), 3);
                S.emgExt(r, :) = mean(S.emgM(r, :, extIdx), 3);
                S.emgFlx(r, :) = mean(S.emgM(r, :, flxIdx), 3);
            end
        end
        % Slow waveform of the component from the epoched sources (500 Hz, ms)
        Q = EP{trial}.EEG_stream.Preprocessed;
        if size(Q.Sources{e}, 1) >= ic
            tq = double(Q.Times{e}(:)).' / 1000;                   % s, EEG clock
            src = double(Q.Sources{e}(ic, :));
            fs = 1 / median(diff(tq));
            srcLP = lowpass_fir(src - mean(src), fs, o.SlowCutoffHz);
            phq = linspace(0, 100, numel(tq));                      % epoch spans the cycle; transition from the EXP times
            fracTr = (tTr - tS) / (tE - tS);
            phq = phase_of(phq, 0, 100*fracTr, 100, o.TransPct);
            S.slow(r, :) = interp1(phq, srcLP, pct, 'linear', 'extrap');
        end
    end
    fprintf('%d cycles, IC %d\n', n, ic);
    Kc{si} = S;
end
K = [Kc{:}];
if ~isempty(o.CacheFile)
    stamp = char(datetime('now')); %#ok<NASGU>
    save(o.CacheFile, 'K', 'stamp', '-v7.3');
    fprintf('          cached in %s\n', o.CacheFile);
end
end

function ph = phase_of(t, tS, tTr, tE, transPct)
%PHASE_OF  Piecewise linear time to percent of cycle, transition at transPct.
ph = nan(size(t));
a = t <= tTr; b = t > tTr;
ph(a) = transPct * (t(a) - tS) / (tTr - tS);
ph(b) = transPct + (100 - transPct) * (t(b) - tTr) / (tE - tTr);
end

function y = lowpass_fir(x, fs, fc)
%LOWPASS_FIR  Zero-phase windowed-sinc low-pass (no Signal Processing Toolbox).
M = round(1.5 * fs / fc); if mod(M, 2) == 0, M = M + 1; end
n = -(M-1)/2:(M-1)/2;
u = 2 * fc / fs * n; s = ones(size(u)); nz = u ~= 0; s(nz) = sin(pi*u(nz)) ./ (pi*u(nz));
h = s .* (0.54 - 0.46 * cos(2*pi*(0:M-1)/(M-1)));
h = h / sum(h);
xp = [repmat(x(1), 1, (M-1)/2), x, repmat(x(end), 1, (M-1)/2)];
y = conv(xp, h, 'valid');
end
