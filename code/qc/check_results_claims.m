function R = check_results_claims(idPrefix)
% CHECK_RESULTS_CLAIMS  Recompute the Results numbers under review and
% compare them with the values written in the manuscript.
%
%   check_results_claims          % every row of results_claims.csv
%   check_results_claims('TE')    % only rows whose id starts with 'TE'
%   R = check_results_claims(...) % also return the comparison table
%
% Only claims raised by a PI or reviewer are listed in the CSV; see
% README.md in this folder for the comment log. A log of each run is
% written to docs/qc/.

    if nargin < 1, idPrefix = ''; end

    thisFile = mfilename('fullpath');
    if isempty(thisFile) || contains(thisFile, 'LiveEditorEvaluationHelper')
        thisFile = which('check_results_claims');
    end
    qcDir = fileparts(thisFile);
    addpath(fullfile(fileparts(qcDir), 'config'));
    cfg = kneeexo_config();
    add_code_paths(cfg);
    addpath(fullfile(qcDir, 'checks'));

    logDir = fullfile(cfg.docs, 'qc');
    if ~exist(logDir, 'dir'), mkdir(logDir); end
    logFile = fullfile(logDir, sprintf('qc_%s%s.txt', ...
        datestr(now, 'yyyy-mm-dd_HHMM'), prefixTag(idPrefix)));
    diary(logFile); cleanup = onCleanup(@() diary('off'));

    fprintf('=== Results QC (%s) ===\n', datestr(now));
    opts = detectImportOptions(fullfile(qcDir, 'results_claims.csv'), 'TextType', 'string');
    opts = setvartype(opts, {'id','section','raised_by','quantity','relation','check'}, 'string');
    C = readtable(fullfile(qcDir, 'results_claims.csv'), opts);
    if ~isempty(idPrefix)
        C = C(startsWith(C.id, idPrefix), :);
    end
    fprintf('%d claims selected\n', height(C));
    if height(C) == 0, R = C; return; end

    % Run each check function once and cache its output.
    fns = unique(C.check, 'stable');
    V = struct();
    for k = 1:numel(fns)
        fprintf('\nRunning %s ...\n', fns(k));
        V.(fns(k)) = feval(fns(k), cfg);
    end

    computed = nan(height(C),1);
    pass     = false(height(C),1);
    for r = 1:height(C)
        v = V.(C.check(r));
        if ~isfield(v, C.quantity(r))
            fprintf('  %s: %s does not return "%s"\n', C.id(r), C.check(r), C.quantity(r));
            continue
        end
        x = v.(C.quantity(r));
        computed(r) = x;
        switch C.relation(r)
            case 'eq', pass(r) = round(x, C.decimals(r)) == C.manuscript(r);
            case 'le', pass(r) = x <= C.manuscript(r);
            case 'lt', pass(r) = x <  C.manuscript(r);
            otherwise, error('Unknown relation "%s" in %s', C.relation(r), C.id(r));
        end
    end

    fprintf('\n%-7s %-20s %-4s %12s %12s  %s\n', 'id', 'quantity', 'rel', 'manuscript', 'computed', 'result');
    for r = 1:height(C)
        if pass(r), res = 'PASS'; else, res = '** FAIL **'; end
        fprintf('%-7s %-20s %-4s %12g %12.5g  %s\n', C.id(r), C.quantity(r), ...
            C.relation(r), C.manuscript(r), computed(r), res);
    end
    fprintf('\n%d of %d PASS. Log: %s\n', sum(pass), height(C), logFile);

    C.computed = computed;
    C.pass     = pass;
    R = C;
end

function t = prefixTag(p)
    if isempty(p), t = ''; else, t = ['_' char(p)]; end
end
