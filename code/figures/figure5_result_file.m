function f = figure5_result_file(cfg, name)
%FIGURE5_RESULT_FILE  Locate a result file behind Figure 5.
%
%   f = figure5_result_file(cfg, 'timelock_results.mat')
%
%   Looks first for a file you computed yourself, in <cfg.figures>/Figure5 or
%   its timelock folder, and then for the committed copy in
%   <cfg.derived>/Figure5. On a fresh clone the committed copy is used.
%
%   Part of the KneeExo-EEG analysis code.

candidates = { ...
    fullfile(cfg.figures, 'Figure5', name), ...
    fullfile(cfg.figures, 'Figure5', 'timelock', name), ...
    fullfile(cfg.derived, 'Figure5', name)};
for k = 1:numel(candidates)
    if isfile(candidates{k})
        f = candidates{k};
        fprintf('          %s\n', f);
        return
    end
end
error('figure5_result_file:NotFound', ...
    '%s is not in %s or %s.', name, fullfile(cfg.figures, 'Figure5'), ...
    fullfile(cfg.derived, 'Figure5'));
end
