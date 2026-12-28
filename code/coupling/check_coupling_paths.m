function check_coupling_paths(C)
%CHECK_COUPLING_PATHS  Verify that every folder holds what this analysis expects.
%
%   CHECK_COUPLING_PATHS(C) stops with an error if one of the three data folders
%   of COUPLING_CONFIG is missing or incomplete. It is called when these files
%   are about to be read, not when the settings are, because drawing a stored
%   result needs none of them.
%
%   Each folder is identified by a file that only that folder has, so a folder
%   that exists but is the wrong one is caught as surely as a missing folder.
%   Every participant is checked, because a single absent sub-<n> folder is
%   otherwise found only when the loop reaches it.
%
%   See also COUPLING_CONFIG, ENSURE_COUPLING_INPUTS.
%
%   Part of the KneeExo-EEG analysis code.

if isempty(C.cfg.raw)
    error('check_coupling_paths:NoData', ...
        ['This step reads the data release, and cfg.raw is not set. Set it in ' ...
        'config/local_paths.m. See "Data release" in code/README.md.']);
end

names  = {'icatimef', 'epochs', 'study'};
values = {C.paths.icatimef, C.paths.epochs, C.paths.study};

% A folder that exists but is also one of the others is always a mistake.
for a = 1:numel(names)
    for b = a+1:numel(names)
        if strcmpi(strip_sep(values{a}), strip_sep(values{b}))
            error('check_coupling_paths:DuplicatePath', ...
                ['The "%s" and "%s" folders both point at\n  %s\nThey hold ' ...
                'different data and cannot be the same folder. Fix them in ' ...
                'coupling_config.m.'], names{a}, names{b}, values{a});
        end
    end
end

for k = 1:numel(names)
    if exist(values{k}, 'dir') ~= 7
        error('check_coupling_paths:MissingFolder', ...
            ['Cannot find the "%s" folder at\n  %s\nSet it in ' ...
            'coupling_config.m under "where the raw data live".'], ...
            names{k}, values{k});
    end
end

% Single-trial time-frequency files.
missing = {};
for s = C.subjects
    f = fullfile(C.paths.icatimef, sprintf('S%d.icatimef', s));
    if exist(f, 'file') ~= 2
        missing{end+1} = sprintf('S%d.icatimef', s); %#ok<AGROW>
    end
end
report_missing(missing, 'icatimef', C.paths.icatimef, ...
    ['the single-trial time-frequency files. They are not part of the data ' ...
    'release. precompute/run_ersp_precompute.m computes them']);

% Epoched experiment streams.
missing = {};
for s = C.subjects
    d = fullfile(C.paths.epochs, sprintf('sub-%d', s));
    for f = {'Epochs_FlextoFlex_based.mat', 'Trials_Info.mat'}
        if exist(fullfile(d, f{1}), 'file') ~= 2
            missing{end+1} = fullfile(sprintf('sub-%d', s), f{1}); %#ok<AGROW>
        end
    end
end
report_missing(missing, 'epochs', C.paths.epochs, ...
    'the epoched experiment streams');

% The clustering STUDY of the cluster being analysed.
studyFile = fullfile(C.paths.study, C.cluster, [C.cluster '.study']);
if exist(studyFile, 'file') ~= 2
    error('check_coupling_paths:MissingStudy', ...
        ['Cannot find the STUDY for cluster "%s" at\n  %s\nCheck the cluster ' ...
        'name and the "study" folder in coupling_config.m.'], ...
        C.cluster, studyFile);
end

end


% ----------------------------------------------------------------------------
function report_missing(missing, name, folder, what)
%REPORT_MISSING  One error listing everything absent, not one error per file.

if isempty(missing)
    return
end

shown = missing(1:min(6, numel(missing)));
tail  = '';
if numel(missing) > numel(shown)
    tail = sprintf('\n  ... and %d more', numel(missing) - numel(shown));
end

error('check_coupling_paths:WrongFolder', ...
    ['The "%s" folder\n  %s\ndoes not hold %s. Missing:\n  %s%s\n' ...
    'Either the folder is wrong or the data are incomplete. Set it in ' ...
    'coupling_config.m under "where the raw data live".'], ...
    name, folder, what, strjoin(shown, sprintf('\n  ')), tail);

end


% ----------------------------------------------------------------------------
function p = strip_sep(p)
%STRIP_SEP  Drop a trailing separator so two spellings of one folder compare equal.

while ~isempty(p) && (p(end) == '/' || p(end) == '\')
    p(end) = [];
end

end
