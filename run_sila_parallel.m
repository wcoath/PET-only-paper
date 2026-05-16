% run_sila_parallel.m

clear; clc;

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;  % fallback if run via "Run Section"
end
addpath(scriptDir);
scripts = {
    'sila_wc_wcwm_bootstrap_cohort', ...
    'sila_wc_wcwm_bootstrap_cohort_tracer', ...
    'sila_wc_wcwm_pooled_bootstrap', ...
    'sila_wc_wcwm_bootstrap_tracer', ...
    'sila_studycomp_bootstrap_cohort', ...
    'sila_studycomp_bootstrap_cohort_tracer', ...
    'sila_studycomp_pooled_bootstrap', ... 
    'sila_studycomp_bootstrap_tracer'
};
% scripts = {
%     'sila_wc_wcwm_fullsample_pooled', ...
%     'sila_wc_wcwm_fullsample_cohort', ...
%     'sila_wc_wcwm_bootstrap_cohort', ...
%     'sila_wc_wcwm_bootstrap_cohort_tracer', ...
%     'sila_wc_wcwm_pooled_bootstrap', ...
%     'sila_wc_wcwm_bootstrap_tracer', ...
%     'sila_wc_wcwm_fullsample_cohort_tracer', ...
%     'sila_wc_wcwm_fullsample_tracer', ...
%     'sila_studycomp_fullsample_pooled', ...
%     'sila_studycomp_fullsample_cohort', ...
%     'sila_studycomp_bootstrap_cohort', ...
%     'sila_studycomp_bootstrap_cohort_tracer', ...
%     'sila_studycomp_pooled_bootstrap', ... 
%     'sila_studycomp_bootstrap_tracer', ...
%     'sila_studycomp_fullsample_cohort_tracer', ...
%     'sila_studycomp_fullsample_tracer'
% };
nScripts = numel(scripts);

% Start (or reuse) a parallel pool with 4 workers
nWorkers = 4;
pool = gcp('nocreate');
if isempty(pool)
    pool = parpool('local', nWorkers);
elseif pool.NumWorkers ~= nWorkers
    delete(pool);
    pool = parpool('local', nWorkers);
end

fprintf('Running %d scripts using %d workers...\n', nScripts, pool.NumWorkers);

% Submit jobs
futures(1:nScripts) = parallel.FevalFuture;
for k = 1:nScripts
    futures(k) = parfeval(pool, @runScript, 0, scripts{k}, scriptDir);
    fprintf('  [%d/%d] Submitted: %s\n', k, nScripts, scripts{k});
end

% Wait for completion -- fetch each in submission order so we know which is which
fprintf('\nWaiting for jobs to complete...\n');
tStart = tic;

status   = repmat({'PENDING'}, 1, nScripts);
errMsg   = repmat({''},        1, nScripts);
errStack = cell(1, nScripts);
elapsed  = zeros(1, nScripts);

for k = 1:nScripts
    try
        wait(futures(k));   % block until this specific future is done
        if isempty(futures(k).Error)
            status{k} = 'SUCCESS';
            fprintf('  [DONE] %s\n', scripts{k});
        else
            status{k}   = 'FAILED';
            errMsg{k}   = futures(k).Error.message;
            errStack{k} = futures(k).Error.stack;
            fprintf('  [FAIL] %s\n', scripts{k});
        end
    catch ME
        status{k} = 'FAILED';
        errMsg{k} = ME.message;
        if isprop(ME, 'stack'); errStack{k} = ME.stack; end
        fprintf('  [FAIL] %s\n', scripts{k});
    end

    if ~isempty(futures(k).StartDateTime) && ~isempty(futures(k).FinishDateTime)
        elapsed(k) = seconds(futures(k).FinishDateTime - futures(k).StartDateTime);
    end
end

totalTime = toc(tStart);

% ----- Summary -----
fprintf('\n========== SUMMARY ==========\n');
fprintf('Total wall-clock time: %.1f s\n', totalTime);
nSuccess = sum(strcmp(status, 'SUCCESS'));
nFailed  = sum(strcmp(status, 'FAILED'));
fprintf('Succeeded: %d / %d\n', nSuccess, nScripts);
fprintf('Failed:    %d / %d\n', nFailed,  nScripts);

if nFailed > 0
    fprintf('\n--- Failure details ---\n');
    for k = 1:nScripts
        if strcmp(status{k}, 'FAILED')
            fprintf('\n[%s]\n', scripts{k});
            fprintf('  Message: %s\n', errMsg{k});
            if ~isempty(errStack{k})
                fprintf('  Where:\n');
                for s = 1:min(5, numel(errStack{k}))
                    fprintf('    %s (line %d) in %s\n', ...
                        errStack{k}(s).name, errStack{k}(s).line, errStack{k}(s).file);
                end
            end
        end
    end
end

% ===== Local function (must be at end of file) =====
function runScript(scriptName, scriptDir)
    addpath(scriptDir);
    cd(scriptDir);          % in case scripts use relative paths to data
    feval(scriptName);
end