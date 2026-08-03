function sila_final_full_pooled_bootstrap()
% SILA_FINAL_FULL_POOLED_BOOTSTRAP  (parallelized)
%
% Bootstrap counterpart to sila_final_full_pooled_single.m.
%
% Runs the hybrid pooled SILA bootstrap (SILA_GMM_hybrid_bootstrap_light.m)
% once per processing method (TEMPOS-WC -> wc, TEMPOS-COMP -> wcwm) on the
% full no-holdout sample, with the SAME core parameters used in the single
% (non-bootstrap) fit:
%
%       dt   = 0.25
%       val0 = 20      (fixed Centiloid threshold; use_gmm = false)
%       maxi = 200
%       truncate_aget0 = 'yes'
%       extrap_years   = max(tsila.adtime)   <-- per replicate
%
% The ONLY difference from a fixed extrap window is that extrap_years is
% set to 'max_adtime' so SILA_GMM_hybrid_bootstrap_light recomputes it as
% max(tsila_b.adtime) for EACH bootstrap replicate's fitted curve. This
% mirrors sila_final_full_pooled_single.m, where the single fit is
% estimated with extrap_years = max(tsila.adtime).
%
% This is NOT stratified: there is no pooled-vs-stratified comparison and
% no demographic / tracer splitting. Each job is a single pooled bootstrap
% for one processing method.
%
% PARALLELIZATION
% ---------------------------------------------------------------------
% The two processing-method jobs are independent, so they are dispatched
% across a parallel pool with parfeval (same pattern as
% sila_studycomp_strata_paired_bootstrap_cohort_tracer_trunc.m). Data is
% loaded ONCE in the client and each worker is handed only its own
% pre-sliced subset, so the large CSV is not re-read per job. All file
% writing happens on the CLIENT to avoid workers contending on the shared
% network drive.
%
% previous function that prepares these data is prep_centiloids.R and
% uses the full sample (no holdout)

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% Path holding SILA core functions (SILA.m, ILLA.m, SILA_estimate.m) AND
% SILA_GMM_hybrid_bootstrap_light.m. Passed to each worker so the function
% is visible on the worker process (workers do not inherit client paths
% added at runtime). Adjust if the bootstrap function lives elsewhere.
silaPath = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main';

% =========================================================================
% LOAD DATA  (once, in the client) - matches sila_final_full_pooled_single.m
% =========================================================================
t = readtable(['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
    'PETonly_clock_paper/data/' ...
    'MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv']);
t = t(t.drop_flag == 0, :);                    % single-tracer trajectories
t = t(:, {'subid','pet_age','cl','tracer','cohort','proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');

% =========================================================================
% CONFIGURATION
% =========================================================================
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_bootstrap';
if ~exist(output_dir, 'dir'); mkdir(output_dir); end

B   = 1000;          % bootstrap replicates
dt  = 0.25;          % Euler step (years)            (matches single fit)
cp  = 20;            % fixed Centiloid threshold      (use_gmm = false)
mxi = 200;           % max integration iterations     (matches single fit)
nWorkers = 2;        % one worker per processing method
align    = 'last';   % SILA_estimate alignment: 'first','last','all'
truncate = 'yes';    % truncate_aget0                 (matches single fit)
extrap   = 'max_adtime';   % <-- per-replicate extrap_years = max(tsila_b.adtime)

% Retain the per-replicate raw bootstrap dataset (boot_data) and the
% per-replicate subject onset rows (boot_onsets)? The ci_table is built
% on-the-fly and stays correct even if save_boot_onsets = false. Set
% either to false for large B if disk/memory is a concern.
save_boot_data   = true;
save_boot_onsets = true;

% Smoothing kernel handling.
%   sk_mode = 'auto'    -> sk = [] : SILA optimizes the LOESS kernel for
%                          EVERY replicate, exactly reproducing the single
%                          fit's behaviour. Most faithful, but ~11x more
%                          ILLA fits per replicate (slow at large B).
%   sk_mode = 'preopt'  -> optimize the kernel ONCE per job on the full
%                          pooled data (no resampling) and pass it as a
%                          fixed 'sk' to every replicate. The optimal
%                          kernel is a property of the cohort, not of any
%                          single resample, so this is a reasonable speedup
%                          with little methodological cost. Recommended for
%                          large B.
sk_mode = 'preopt';

% Worker verbosity. Worker fprintf does NOT stream live; it is captured in
% each future's Diary and printed by the client when that job finishes.
worker_verbose = true;

% Master RNG seed for reproducibility. Each parfeval worker has its own
% random stream, so a single client-side rng() cannot reproduce the
% bootstrap. Instead every job seeds ITS OWN RNG at the start of runOneJob
% using master_seed + job_index, making draws deterministic regardless of
% which worker picks the job up. Use [] to disable seeding (non-reproducible).
master_seed = 20260609;

% Processing methods (matches sila_final_full_pooled_single.m).
%   col 1 = proc string in the data; col 2 = short tag for filenames.
proc_methods = { ...
    'TEMPOS-WC',   'wc'   ; ...
    'TEMPOS-COMP', 'wcwm' };

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;   % fallback if run via "Run Section"
end

% =========================================================================
% BUILD JOB LIST  (one job per processing method)
% Each job carries its own pre-sliced data so workers never re-read the CSV.
% =========================================================================
jobs = struct('label', {}, 'stem', {}, 'age', {}, 'val', {}, ...
              'subid', {}, 'seed', {}, 'sk', {});

for ip = 1:size(proc_methods, 1)
    proc_name = proc_methods{ip, 1};
    proc_tag  = proc_methods{ip, 2};
    tp = t(strcmp(t.proc, proc_name), :);

    if isempty(tp)
        fprintf('Skipping %s: no rows with proc == "%s".\n', proc_tag, proc_name);
        continue
    end

    fprintf('  %s: %d subjects / %d observations\n', ...
        proc_tag, numel(unique(tp.subid)), height(tp));

    j = struct();
    j.label = proc_tag;
    j.stem  = sprintf('%s_final_pooled_bootstrap', proc_tag);
    j.age   = tp.age;
    j.val   = tp.val;
    j.subid = tp.subid;
    % Per-job seed: master + job index. Stable across runs (jobs built in a
    % fixed proc order), independent across jobs and across workers.
    if isempty(master_seed)
        j.seed = [];
    else
        j.seed = master_seed + numel(jobs) + 1;
    end
    j.sk = [];   % filled below if sk_mode == 'preopt'
    jobs(end+1) = j; %#ok<AGROW>
end

nJobs = numel(jobs);
if nJobs == 0
    error('No runnable jobs were built; check data and proc column.');
end

% =========================================================================
% OPTIONAL: PRE-OPTIMIZE THE SMOOTHING KERNEL  (once per job, on client)
%
% By default SILA.m optimizes its LOESS kernel by trying 11 candidate
% sizes (a full ILLA fit + backwards estimate each). Inside the bootstrap
% that repeats for EVERY replicate (B * 11 inner ILLA fits per job). The
% optimal kernel is a cohort property, not a property of any single
% resample, so optimizing once on the full pooled data and reusing it as a
% fixed 'sk' gives ~11x speedup. Only runs when sk_mode == 'preopt'.
% =========================================================================
if strcmpi(sk_mode, 'preopt')
    fprintf('\nPre-optimizing SILA smoothing kernel for each job (sk_mode = preopt)...\n');
    t_preopt = tic;
    for k = 1:nJobs
        t_job = tic;
        try
            [~, tdrs_pre] = SILA(jobs(k).age, jobs(k).val, jobs(k).subid, ...
                                 dt, cp, mxi);
            jobs(k).sk = tdrs_pre.skern(1);   % constant column; first element
            fprintf('  [%d/%d] %s  sk = %.3f  (%.1f s)\n', ...
                k, nJobs, jobs(k).label, jobs(k).sk, toc(t_job));
        catch ME
            fprintf(2, '  [%d/%d] %s  PRE-OPT FAILED: %s\n', ...
                k, nJobs, jobs(k).label, ME.message);
            fprintf(2, '         falling back to per-replicate kernel optimization for this job.\n');
            jobs(k).sk = [];   % empty -> bootstrap optimizes per replicate
        end
    end
    fprintf('Kernel pre-optimization done in %.1f s.\n\n', toc(t_preopt));
else
    fprintf(['\nsk_mode = auto: SILA will optimize the kernel per replicate ' ...
        '(faithful to single fit; slower at large B).\n\n']);
end

% =========================================================================
% START A FRESH PARALLEL POOL
% Always tear down any existing pool and create a new one. Reusing a stale
% pool has caused silent failures where futures sit "queued" forever.
% =========================================================================
existing = gcp('nocreate');
if ~isempty(existing)
    n_outstanding = numel(existing.FevalQueue.QueuedFutures) ...
                  + numel(existing.FevalQueue.RunningFutures);
    if n_outstanding > 0
        fprintf(['Found existing pool with %d workers and %d outstanding ', ...
                 'futures; cancelling them before tearing down.\n'], ...
                 existing.NumWorkers, n_outstanding);
        cancel(existing.FevalQueue.QueuedFutures);
        cancel(existing.FevalQueue.RunningFutures);
    else
        fprintf('Found existing pool with %d workers; deleting it for a clean start.\n', ...
            existing.NumWorkers);
    end
    delete(existing);
end
pool = parpool('local', min(nWorkers, nJobs));
fprintf('Pool ready: %d workers.\n', pool.NumWorkers);

% Smoke test: confirm workers can execute a trivial job before submitting
% real work, so we fail fast rather than hang overnight.
try
    f_test = parfeval(pool, @() 1 + 1, 1);
    if wait(f_test, 'finished', 60)
        if ~isempty(f_test.Error)
            error('Pool smoke test errored: %s', f_test.Error.message);
        end
        fprintf('Pool smoke test passed (workers can execute).\n');
    else
        cancel(f_test);
        error(['Pool smoke test timed out: no worker started a trivial job ', ...
               'within 60 s. The pool is unhealthy; investigate worker ', ...
               'startup (drive mapping, MATLAB licence, antivirus) before re-running.']);
    end
catch ME
    delete(pool);
    rethrow(ME);
end

fprintf('Running %d pooled-bootstrap jobs using %d workers...\n', ...
    nJobs, pool.NumWorkers);

% =========================================================================
% SUBMIT JOBS
% runOneJob returns 5 tables so they can be written by the CLIENT (writing
% from workers to a shared network drive can race / contend).
% =========================================================================
futures(1:nJobs) = parallel.FevalFuture;
for k = 1:nJobs
    futures(k) = parfeval(pool, @runOneJob, 5, jobs(k), ...
        dt, cp, mxi, B, scriptDir, silaPath, worker_verbose, ...
        save_boot_data, save_boot_onsets, align, extrap, truncate);
    fprintf('  [%d/%d] Submitted: %s\n', k, nJobs, jobs(k).label);
end

% Confirm at least ONE job has actually started within a startup window.
startup_window = 120;   % seconds
fprintf('Verifying at least one worker has picked up a job (<= %d s)...\n', ...
    startup_window);
t_check = tic;
moving = false;
while toc(t_check) < startup_window
    states = {futures.State};
    if any(strcmp(states, 'running')) || any(strcmp(states, 'finished'))
        moving = true;
        break
    end
    pause(2);
end
if ~moving
    fprintf(2, ['ABORTING: no job entered "running" within %d s. All %d are ', ...
        'still queued, so workers are not picking up work. Likely causes: ', ...
        'dead pool, workers cannot access G:\\ drive, licence issue. ', ...
        'Cancelling all futures and exiting.\n'], startup_window, nJobs);
    cancel(futures);
    delete(pool);
    return
end
fprintf('Workers active; proceeding to wait loop.\n');

% Export into the BASE workspace so a Ctrl-C out of the wait loop still
% leaves futures/jobs/pool inspectable at the prompt.
assignin('base', 'futures', futures);
assignin('base', 'jobs',    jobs);
assignin('base', 'pool',    pool);

% =========================================================================
% WAIT FOR COMPLETION
% fprintf inside a worker is NOT streamed live; it is captured in
% future.Diary and dumped here when the job finishes. We report in
% COMPLETION order via fetchNext, dump each diary, and heartbeat every ~30 s.
% =========================================================================
fprintf(['\nWaiting for jobs to complete...\n' ...
         '(worker progress is buffered and printed per-job on completion;\n' ...
         ' a heartbeat prints every ~30 s while waiting)\n\n']);
tStart = tic;

status   = repmat({'PENDING'}, 1, nJobs);
errMsg   = repmat({''},        1, nJobs);
errStack = cell(1, nJobs);
elapsed  = zeros(1, nJobs);

nDone        = 0;
beatInterval = 30;   % seconds between heartbeats

while nDone < nJobs

    [k, bootOut1, bootOut2, bootOut3, bootOut4, bootOut5] = ...
        fetchNext(futures, beatInterval);

    if isempty(k)
        nRun = sum(strcmp({futures.State}, 'running'));
        nQ   = sum(strcmp({futures.State}, 'queued'));
        fprintf('  ... still working: %d done, %d running, %d queued  (%.0f s elapsed)\n', ...
            nDone, nRun, nQ, toc(tStart));
        continue
    end

    nDone = nDone + 1;

    % --- Surface the worker's captured output for this job ---------------
    diaryText = futures(k).Diary;
    if ~isempty(strtrim(diaryText))
        fprintf('\n----- worker log: %s -----\n', jobs(k).label);
        fprintf('%s', diaryText);
        if ~endsWith(diaryText, newline); fprintf('\n'); end
        fprintf('----- end worker log: %s -----\n', jobs(k).label);
    end

    if isempty(futures(k).Error)
        try
            boot_tsila  = bootOut1;
            boot_tdrs   = bootOut2;
            boot_onsets = bootOut3;
            boot_data   = bootOut4;
            ci_table    = bootOut5;

            stem = jobs(k).stem;
            writetable(ci_table, ...
                fullfile(output_dir, [stem '_ci_table.csv']));
            if ~isempty(boot_tsila)
                writetable(boot_tsila, ...
                    fullfile(output_dir, [stem '_boot_tsila.csv']));
            end
            if ~isempty(boot_tdrs)
                writetable(boot_tdrs, ...
                    fullfile(output_dir, [stem '_boot_tdrs.csv']));
            end
            if ~isempty(boot_onsets)
                writetable(boot_onsets, ...
                    fullfile(output_dir, [stem '_boot_onsets.csv']));
            end
            if ~isempty(boot_data)
                writetable(boot_data, ...
                    fullfile(output_dir, [stem '_boot_data.csv']));
            end

            status{k} = 'SUCCESS';
            n_subj = height(ci_table);
            fprintf('  [DONE %d/%d] %s : %d subjects in CI table\n', ...
                nDone, nJobs, jobs(k).label, n_subj);
        catch ME
            status{k} = 'FAILED';
            errMsg{k} = ME.message;
            if isprop(ME, 'stack'); errStack{k} = ME.stack; end
            fprintf('  [FAIL %d/%d] %s (writing outputs failed)\n', ...
                nDone, nJobs, jobs(k).label);
        end
    else
        status{k}   = 'FAILED';
        errMsg{k}   = futures(k).Error.message;
        errStack{k} = futures(k).Error.stack;
        fprintf('  [FAIL %d/%d] %s\n', nDone, nJobs, jobs(k).label);
    end

    if ~isempty(futures(k).StartDateTime) && ~isempty(futures(k).FinishDateTime)
        elapsed(k) = seconds(futures(k).FinishDateTime - futures(k).StartDateTime);
    end
end

totalTime = toc(tStart);

% =========================================================================
% SUMMARY
% =========================================================================
fprintf('\n========== SUMMARY ==========\n');
fprintf('Total wall-clock time: %.1f s\n', totalTime);
nSuccess = sum(strcmp(status, 'SUCCESS'));
nFailed  = sum(strcmp(status, 'FAILED'));
fprintf('Succeeded: %d / %d\n', nSuccess, nJobs);
fprintf('Failed:    %d / %d\n', nFailed,  nJobs);

if nFailed > 0
    fprintf('\n--- Failure details ---\n');
    for k = 1:nJobs
        if strcmp(status{k}, 'FAILED')
            fprintf('\n[%s]\n', jobs(k).label);
            fprintf('  Message: %s\n', errMsg{k});
            if ~isempty(errStack{k})
                fprintf('  Where:\n');
                for s = 1:min(5, numel(errStack{k}))
                    fprintf('    %s (line %d) in %s\n', ...
                        errStack{k}(s).name, errStack{k}(s).line, ...
                        errStack{k}(s).file);
                end
            end
        end
    end
end

fprintf('\nOutputs in: %s\n', output_dir);

end % ===================== MAIN FUNCTION END =============================


% =========================================================================
% LOCAL FUNCTION: run one pooled-bootstrap job on a worker
%   Returns the five tables to the client, which handles all file writing.
% =========================================================================
function [boot_tsila, boot_tdrs, boot_onsets, boot_data, ci_table] = ...
    runOneJob(job, dt, cp, mxi, B, scriptDir, silaPath, worker_verbose, ...
              save_boot_data, save_boot_onsets, align, extrap, truncate)

    addpath(scriptDir);   % ensure SILA_GMM_hybrid_bootstrap_light is visible
    addpath(silaPath);    % ensure SILA / ILLA / SILA_estimate are visible

    % Seed THIS worker's RNG for THIS job so the bootstrap is reproducible
    % regardless of which worker picks the job up.
    if ~isempty(job.seed)
        rng(job.seed, 'twister');
    end

    if worker_verbose
        if isempty(job.seed)
            seed_str = 'unseeded';
        else
            seed_str = sprintf('%d', job.seed);
        end
        if isempty(job.sk)
            sk_str = 'auto';
        else
            sk_str = sprintf('%.3f', job.sk);
        end
        if ischar(extrap) || isstring(extrap)
            extrap_str = char(extrap);
        else
            extrap_str = sprintf('%g', extrap);
        end
        fprintf('>>> START %s  (B=%d, seed=%s, sk=%s, extrap=%s, trunc=%s)\n', ...
            job.label, B, seed_str, sk_str, extrap_str, truncate);
    end

    % Fixed-threshold pooled bootstrap (use_gmm = false). extrap_years is
    % 'max_adtime', so each replicate uses max(tsila_b.adtime) as its
    % extrapolation window - reproducing sila_final_full_pooled_single.m.
    [boot_tsila, boot_tdrs, boot_onsets, boot_data, ci_table, ~] = ...
        SILA_GMM_hybrid_bootstrap_light( ...
            job.age, job.val, job.subid, ...
            dt, cp, mxi, B, ...
            'sk',               job.sk, ...
            'use_gmm',          false, ...
            'align_event',      align, ...
            'truncate_aget0',   truncate, ...
            'extrap_years',     extrap, ...
            'save_boot_data',   save_boot_data, ...
            'save_boot_onsets', save_boot_onsets, ...
            'verbose',          worker_verbose);

    if worker_verbose
        fprintf('>>> END %s\n', job.label);
    end
end
