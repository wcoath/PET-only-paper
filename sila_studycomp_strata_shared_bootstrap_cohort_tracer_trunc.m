function sila_studycomp_strata_shared_bootstrap_cohort_tracer_trunc()
% SILA_STUDYCOMP_STRATA_SHARED_BOOTSTRAP  (parallelized, shared resamples)
%
% SHARED-RESAMPLE VERSION of
% sila_studycomp_strata_paired_bootstrap_cohort_tracer_trunc.m.
% Identical except that, for each stratifying variable, every processing
% method uses the SAME participant resample and the SAME noise deviates in
% replicate b (see BUILD JOB LIST). Between-method contrasts can then be
% computed replicate-by-replicate rather than from independent replicates.
% Requires the updated SILA_strata_hybrid_bootstrap.m ('boot_ids',
% 'rep_seed_base', 'max_scans' options). Writes to a separate output folder.
%
% Runs the PAIRED pooled-vs-stratified SILA bootstrap
% (SILA_strata_hybrid_bootstrap.m) for each processing method and each
% stratifying variable of interest (sex, APOE e4 status, cohort, tracer).
%
% This replaces the design in sila_studycomp_pooled_apoe_sex_bootstrap.m,
% where each subgroup (e.g. females, males) was bootstrapped with its own
% independent pooled call. That design cannot answer "does an individual's
% onset estimate change materially under a stratified vs pooled model?"
% because the female-only and pooled fits came from different resamples,
% so the difference is not paired and resampling noise does not cancel.
%
% Here, for each (processing method x strata variable) combination, a
% SINGLE call resamples once per replicate and fits BOTH the pooled model
% and the per-level stratified models on that SAME resample, yielding a
% within-replicate paired difference per subject.
%
% PARALLELIZATION
% ---------------------------------------------------------------------
% Each (processing method x strata variable) combination is fully
% independent, so the nested loop is flattened into a job list and the
% jobs are dispatched across a parallel pool with parfeval, mirroring the
% pattern in run_sila_parallel.m. Data is loaded ONCE in the client and
% each worker is handed only its own pre-sliced subset, so the large CSV
% is not re-read per job. Set nWorkers below to match the machine.
%
% previous function that prepares these data is prep_centiloids.R and
% uses the full sample (no holdout)

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% LOAD DATA  (once, in the client)
% =========================================================================
t = readtable(['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
    'PETonly_clock_paper/data/' ...
    'MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv']);
t = t(t.drop_flag == 0, :);
t = t(:, {'subid','pet_age','cl','tracer','cohort','proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');

% =========================================================================
% CONFIGURATION
% =========================================================================
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_shared_bootstrap_cohort_tracer_trunc';
if ~exist(output_dir, 'dir'); mkdir(output_dir); end

B   = 1000;     % bootstrap replicates
dt  = 0.25;     % Euler step (years)
cp  = 20;       % fixed Centiloid threshold (use_gmm = false)
mxi = 200;      % max integration iterations
nWorkers = 6;   % workers for parpool
sk_fixed = 0.2; % FIXED LOESS kernel shared by all pooled + stratified fits
                % across every proc x strata job (avg of the three per-proc
                % auto-optimised kernels) so pooled-vs-strat diffs are
                % comparable across processing methods
align = 'last'; %   'align_event'   - SILA_estimate alignment: 'first','last','all' (def 'last')
extrap = 10; %extrap years for linear model, boosted from default of 3
truncate = 'yes';

% Worker verbosity. Worker fprintf does NOT stream live; it is captured
% in each future's Diary and printed by the client when that job
% finishes. true = full SILA progress per job in the on-completion log
% (useful for small-B test runs); false = quiet workers (cleaner logs
% for large production runs).
worker_verbose = true;

% Whether to retain per-replicate SILA curves (boot_tsila). Each worker
% accumulates B curves in memory before returning them to the client; at
% B = 1000 with N_workers running simultaneously this is the dominant
% memory cost and has caused worker crashes / pool corruption. Set false
% unless you specifically need to plot pooled-vs-stratified curves later
% (diff_summary, boot_diffs, and boot_onsets are unaffected).
save_boot_tsila = true;

% Master RNG seed for reproducibility. Each parfeval worker has its own
% random stream, seeded non-deterministically by the pool at startup, and
% jobs may land on different workers across runs (the scheduler decides).
% So a single rng() call on the client cannot reproduce the bootstrap.
% SHARED VERSION: resamples are drawn on the client from master_seed + strata
% index, and inside the bootstrap the RNG is reset to rep_seed_base + b at
% the start of every replicate, with rep_seed_base identical across
% processing methods. (Original note follows.)
% Instead, every job seeds ITS OWN RNG at the start of runOneJob using
% master_seed + job_index. This makes the random draws inside a given
% (proc x strata) job deterministic and independent of which worker
% picks it up; rerunning the script with the same master_seed (and the
% same data, B, strata config) reproduces results exactly. Use [] to
% disable seeding entirely (default-stream, non-reproducible).
master_seed = 20260520;

% Processing methods (all participants have all of these)
proc_methods = { ...
    'TEMPOS-WC',       'wc'    ; ...
    'TEMPOS-COMP',     'wcwm'  ; ...
    'Study-specific',  'study' };

% Stratifying variables to test pooled-vs-stratified against. The first
% column is the column name in t; the second is a short tag for filenames.
strata_vars = { ...
    'cohort',       'cohort' ; ...
    'tracer',       'tracer' };

% Text values (case-insensitive) treated as "strata missing" and dropped,
% in addition to genuine <missing>/<undefined> and empty/whitespace cells.
% readtable will NOT auto-convert these to missing unless told to, so a
% stray sentinel would otherwise become a spurious stratum level. Add any
% sentinel your CSV uses (e.g. '#N/A', 'Unknown', '-').
missing_tokens = {'NA','N/A','#N/A','NaN','NULL','NONE','.', ...
                  'UNKNOWN','MISSING','UNK','-','--'};

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;   % fallback if run via "Run Section"
end

% =========================================================================
% BUILD JOB LIST  (one job per proc x strata combination)
%
% SHARED-RESAMPLE DESIGN
% For each stratifying variable, the participant resamples are generated
% ONCE here (on the client) and handed to every processing method's job,
% so replicate b uses exactly the same participants under study-specific,
% TEMPOS-WC and TEMPOS-COMP processing. Every job for that stratifying
% variable also receives the same rep_seed_base, so the per-replicate
% noise deviates are identical across processing methods too. Contrasts
% between methods can then be computed replicate-by-replicate.
%
% To make that possible, each job is restricted to the subjects that
% survive the strata filters under ALL processing methods and carry the
% same strata label under all of them (the "common" set).
% =========================================================================

% ---- Pass 1: filter each (proc x strata) slice, as in the original ------
slices = cell(size(proc_methods, 1), size(strata_vars, 1));
for ip = 1:size(proc_methods, 1)
    tp = t(strcmp(t.proc, proc_methods{ip, 1}), :);
    for is = 1:size(strata_vars, 1)
        strata_col = strata_vars{is, 1};

        % Step 1: row-level missing/blank/sentinel mask
        strat_raw = tp.(strata_col);
        if isnumeric(strat_raw) || islogical(strat_raw)
            keep_row = ~isnan(double(strat_raw));
        else
            strat_str = string(strat_raw);
            keep_row  = ~ismissing(strat_str) ...
                      & strlength(strip(strat_str)) > 0 ...
                      & ~ismember(upper(strip(strat_str)), upper(missing_tokens));
        end
        tps = tp(keep_row, :);

        % Step 2: drop subjects with conflicting labels across visits
        subj_ids = unique(tps.subid);
        bad_subj = false(numel(subj_ids), 1);
        for q = 1:numel(subj_ids)
            lv = unique(string(tps.(strata_col)(tps.subid == subj_ids(q))));
            bad_subj(q) = numel(lv) ~= 1;
        end
        tps = tps(~ismember(tps.subid, subj_ids(bad_subj)), :);
        slices{ip, is} = tps;
    end
end

% ---- Pass 2: common subject set + shared resamples per strata variable --
shared_ids  = cell(size(strata_vars, 1), 1);   % B x 1 cell per strata var
common_subj = cell(size(strata_vars, 1), 1);
for is = 1:size(strata_vars, 1)
    strata_col = strata_vars{is, 1};

    % Subjects present under every processing method
    common = slices{1, is}.subid;
    for ip = 2:size(proc_methods, 1)
        common = intersect(common, slices{ip, is}.subid);
    end
    common = unique(common);

    % Same strata label under every processing method
    lab = strings(numel(common), size(proc_methods, 1));
    for ip = 1:size(proc_methods, 1)
        s = slices{ip, is};
        [~, first_row] = unique(s.subid, 'first');
        lab_ip = containers.Map(num2cell(s.subid(first_row)), ...
                                cellstr(string(s.(strata_col)(first_row))));
        for q = 1:numel(common)
            lab(q, ip) = string(lab_ip(common(q)));
        end
    end
    same_lab = all(lab == lab(:, 1), 2);
    common   = common(same_lab);
    lab1     = lab(same_lab, 1);

    all_ids = [];
    for ip = 1:size(proc_methods, 1)
        all_ids = [all_ids; slices{ip, is}.subid]; %#ok<AGROW>
    end
    n_all = numel(unique(all_ids));
    fprintf(['  %s: %d subjects common to all processing methods ' ...
             '(%d excluded: absent under >=1 method or label mismatch)\n'], ...
        strata_col, numel(common), n_all - numel(common));

    % Draw the shared resamples: within-stratum, with replacement, from the
    % common set sorted by id (so the draw does not depend on row order).
    [common, ord] = sort(common);
    lab1 = lab1(ord);
    lvls = unique(lab1);
    if ~isempty(master_seed)
        rng(master_seed + is, 'twister');
    end
    ids_b = cell(B, 1);
    for b = 1:B
        draw = [];
        for L = 1:numel(lvls)
            ids_L = common(lab1 == lvls(L));
            nL    = numel(ids_L);
            draw  = [draw; ids_L(randi(nL, nL, 1))]; %#ok<AGROW>
        end
        ids_b{b} = draw;
    end
    shared_ids{is}  = ids_b;
    common_subj{is} = common;

    % Audit file: the exact participants drawn in every replicate
    audit = table(repelem((1:B)', cellfun(@numel, ids_b)), vertcat(ids_b{:}), ...
                  'VariableNames', {'bootstrap', 'orig_subid'});
    writetable(audit, fullfile(output_dir, ...
        sprintf('shared_resample_ids_%s.csv', strata_vars{is, 2})));
end

% ---- Pass 3: build the jobs ---------------------------------------------
jobs = struct('label', {}, 'stem', {}, 'age', {}, 'val', {}, ...
              'subid', {}, 'strata', {}, 'seed', {}, 'sk', {}, ...
              'boot_ids', {}, 'rep_seed_base', {});

for ip = 1:size(proc_methods, 1)
    proc_tag = proc_methods{ip, 2};
    for is = 1:size(strata_vars, 1)
        strata_col = strata_vars{is, 1};
        strata_tag = strata_vars{is, 2};

        tps = slices{ip, is};
        tps = tps(ismember(tps.subid, common_subj{is}), :);
        if isempty(tps)
            fprintf('Skipping %s|%s: no common subjects.\n', proc_tag, strata_tag);
            continue
        end

        fprintf('  %s|%s: %d subj / %d obs (common set)\n', ...
            proc_tag, strata_tag, numel(unique(tps.subid)), height(tps));

        j = struct();
        j.label  = sprintf('%s | %s', proc_tag, strata_tag);
        j.stem   = sprintf('%s_%s_studycomp_fulldata_paired', proc_tag, strata_tag);
        j.age    = tps.age;
        j.val    = tps.val;
        j.subid  = tps.subid;
        j.strata = tps.(strata_col);
        j.seed   = [];                      % per-replicate seeding used instead
        j.sk     = sk_fixed;
        j.boot_ids = shared_ids{is};        % SAME for every processing method
        if isempty(master_seed)
            j.rep_seed_base = [];
        else
            j.rep_seed_base = master_seed + 1e6 * is;  % SAME across procs
        end
        jobs(end+1) = j; %#ok<AGROW>
    end
end

nJobs = numel(jobs);
if nJobs == 0
    error('No runnable jobs were built; check data and strata columns.');
end

% =========================================================================
% PRE-OPTIMIZE THE SMOOTHING KERNEL  (once per job, on the client)
%
% By default SILA.m optimizes its LOESS smoothing kernel by trying 11
% candidate kernel sizes and running a full ILLA fit + backwards-
% prediction estimate for each. Inside SILA_strata_hybrid_bootstrap that
% optimization is repeated for EVERY model fit in EVERY replicate: with
% k stratum levels and B replicates that is (k+1) * B * 11 inner ILLA
% fits per job. For B=1000 and a binary stratum that is 22,000 ILLA fits
% per job - the dominant cost.
%
% The optimal kernel is a property of the cohort, not of any individual
% bootstrap resample, so re-optimising it per replicate is wasted work.
% We instead run the optimization ONCE here on the pooled data for each
% job, capture the chosen kernel, and pass it as a fixed 'sk' parameter
% into the bootstrap. The bootstrap then does exactly ONE ILLA fit per
% model per replicate instead of 11.
%
% IMPORTANT: we optimize only on the POOLED subset of each job and use
% that same kernel for the stratified fits. Using a different optimal
% kernel for pooled vs each stratum would confound model-SHAPE changes
% (the thing we want to measure) with kernel-SIZE changes (a nuisance),
% so isolating one kernel per job is the correct choice.
% =========================================================================
% fprintf('\nPre-optimizing SILA smoothing kernel for each job...\n');
% t_preopt = tic;
% for k = 1:nJobs
%     t_job = tic;
%     try
%         [~, tdrs_pre] = SILA(jobs(k).age, jobs(k).val, jobs(k).subid, ...
%                              dt, cp, mxi);
%         jobs(k).sk = tdrs_pre.skern(1);   % constant column; first element
%         fprintf('  [%2d/%d] %s  sk = %.3f  (%.1f s)\n', ...
%             k, nJobs, jobs(k).label, jobs(k).sk, toc(t_job));
%     catch ME
%         fprintf(2, '  [%2d/%d] %s  PRE-OPT FAILED: %s\n', ...
%             k, nJobs, jobs(k).label, ME.message);
%         fprintf(2, '         falling back to per-replicate kernel optimization for this job.\n');
%         jobs(k).sk = [];   % empty -> bootstrap will optimize per replicate
%     end
% end
% fprintf('Kernel pre-optimization done in %.1f s.\n\n', toc(t_preopt));

% =========================================================================
% START A FRESH PARALLEL POOL
%
% IMPORTANT: we ALWAYS tear down any existing pool and create a new one.
% Reusing a pool that survived from a previous session has caused failures
% where the pool handle looks healthy (correct NumWorkers) but the worker
% processes are dead or hung, with the result that parfeval submissions
% sit in "queued" forever and the script appears to run but produces
% nothing for hours. A fresh pool every run avoids that whole class of
% silent failure for the cost of ~30 s of pool startup.
% =========================================================================
existing = gcp('nocreate');
if ~isempty(existing)
    n_outstanding = numel(existing.FevalQueue.QueuedFutures) ...
                  + numel(existing.FevalQueue.RunningFutures);
    if n_outstanding > 0
        fprintf(['Found existing pool with %d workers and %d outstanding ', ...
                 'futures from a previous run; cancelling them before ', ...
                 'tearing down.\n'], existing.NumWorkers, n_outstanding);
        cancel(existing.FevalQueue.QueuedFutures);
        cancel(existing.FevalQueue.RunningFutures);
    else
        fprintf('Found existing pool with %d workers; deleting it for a clean start.\n', ...
            existing.NumWorkers);
    end
    delete(existing);
end
pool = parpool('local', nWorkers);
fprintf('Pool ready: %d workers.\n', pool.NumWorkers);

% Sanity check the pool actually responds before submitting real work.
% If workers cannot run a trivial function, parfeval below will never
% start anything either - fail fast here rather than overnight.
try
    f_test = parfeval(pool, @() 1 + 1, 1);
    if wait(f_test, 'finished', 60)
        if ~isempty(f_test.Error)
            error('Pool smoke test errored: %s', f_test.Error.message);
        end
        fprintf('Pool smoke test passed (workers can execute).\n');
    else
        cancel(f_test);
        error(['Pool smoke test timed out: no worker started a trivial ', ...
               'job within 60 s. The pool is unhealthy; investigate ', ...
               'worker startup (drive mapping, MATLAB licence, antivirus) ', ...
               'before re-running.']);
    end
catch ME
    delete(pool);
    rethrow(ME);
end

fprintf('Running %d proc x strata jobs using %d workers...\n', ...
    nJobs, pool.NumWorkers);

% =========================================================================
% SUBMIT JOBS
% runOneJob returns 5 outputs so they can be written by the CLIENT
% (writing from workers to a shared network drive can race / contend).
% =========================================================================
futures(1:nJobs) = parallel.FevalFuture;
for k = 1:nJobs
    futures(k) = parfeval(pool, @runOneJob, 5, jobs(k), ...
        dt, cp, mxi, B, scriptDir, worker_verbose, save_boot_tsila, ...
        align, extrap, truncate);
    fprintf('  [%d/%d] Submitted: %s\n', k, nJobs, jobs(k).label);
end

% Confirm at least ONE job has actually started within a startup window.
% If after this window no future is running or finished, every job is
% silently queued (the failure pattern you saw overnight). Abort early.
startup_window = 120;   % seconds to give pool to pick up at least one job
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
    fprintf(2, ['ABORTING: no job entered "running" within %d s. ', ...
        'All %d are still queued, so workers are not picking up work. ', ...
        'Likely causes: dead pool, workers cannot access G:\\ drive, ', ...
        'licence issue. Cancelling all futures and exiting.\n'], ...
        startup_window, nJobs);
    cancel(futures);
    delete(pool);
    return
end
fprintf('Workers active; proceeding to wait loop.\n');

% Export futures and jobs into the BASE workspace so that if you Ctrl-C
% out of the wait loop, you can still inspect them at the prompt:
%   {futures.State}      - per-job state
%   {futures.Error}      - per-job error (non-empty = that job errored)
%   futures(k).Diary     - captured worker stdout for job k
%   cancel(futures)      - kill any still-queued/running jobs
% Without this, those variables vanish the moment this function exits.
assignin('base', 'futures', futures);
assignin('base', 'jobs',    jobs);
assignin('base', 'pool',    pool);

% =========================================================================
% WAIT FOR COMPLETION
%
% NOTE ON SILENCE: fprintf inside a parfeval worker is NOT streamed to
% this console live; it is captured in future.Diary and only available
% once that job finishes. So during the run you will not see the
% SILA_strata_hybrid_bootstrap progress in real time no matter what
% 'verbose' is set to. To compensate we (a) report jobs in COMPLETION
% order via fetchNext (so a slow job 1 does not hide that jobs 2-4 are
% done), (b) dump each worker's captured diary when it finishes, and
% (c) print a heartbeat every ~30 s so it is clear the client is alive.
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
lastBeat     = tic;
beatInterval = 30;   % seconds between heartbeats

while nDone < nJobs

    % Wait for the NEXT job to finish, but time out periodically so we
    % can emit a heartbeat instead of blocking silently forever.
    [k, bootOut1, bootOut2, bootOut3, bootOut4, bootOut5] = ...
        fetchNext(futures, beatInterval);

    if isempty(k)
        % Timed out with nothing newly finished -> heartbeat
        nRun  = sum(strcmp({futures.State}, 'running'));
        nQ    = sum(strcmp({futures.State}, 'queued'));
        fprintf('  ... still working: %d done, %d running, %d queued  (%.0f s elapsed)\n', ...
            nDone, nRun, nQ, toc(tStart));
        lastBeat = tic; %#ok<NASGU>
        continue
    end

    nDone = nDone + 1;

    % --- Surface the worker's captured output for this job ------------
    diaryText = futures(k).Diary;
    if ~isempty(strtrim(diaryText))
        fprintf('\n----- worker log: %s -----\n', jobs(k).label);
        fprintf('%s', diaryText);
        if ~endsWith(diaryText, newline); fprintf('\n'); end
        fprintf('----- end worker log: %s -----\n', jobs(k).label);
    end

    if isempty(futures(k).Error)
        try
            boot_onsets  = bootOut1;
            boot_diffs   = bootOut2;
            diff_summary = bootOut3;
            boot_tsila   = bootOut4;
            boot_tdrs    = bootOut5;

            stem = jobs(k).stem;
            writetable(diff_summary, ...
                fullfile(output_dir, [stem '_diff_summary.csv']));
            writetable(boot_diffs, ...
                fullfile(output_dir, [stem '_boot_diffs.csv']));
            writetable(boot_onsets, ...
                fullfile(output_dir, [stem '_boot_onsets.csv']));
            if ~isempty(boot_tsila)
                writetable(boot_tsila, ...
                    fullfile(output_dir, [stem '_boot_tsila.csv']));
            end
            if ~isempty(boot_tdrs)
                writetable(boot_tdrs, ...
                    fullfile(output_dir, [stem '_boot_tdrs.csv']));
            end

            status{k} = 'SUCCESS';
            if height(diff_summary) > 0
                n_subj = height(diff_summary);
                n_mat  = sum(diff_summary.materially_different);
                fprintf('  [DONE %d/%d] %s : %d subjects, %d (%.1f%%) materially different\n', ...
                    nDone, nJobs, jobs(k).label, n_subj, n_mat, ...
                    100 * n_mat / n_subj);
            else
                fprintf('  [DONE %d/%d] %s : no paired subjects (check strata sizes)\n', ...
                    nDone, nJobs, jobs(k).label);
            end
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
% LOCAL FUNCTION: run one proc x strata job on a worker
%   Returns the five tables to the client, which handles all file writing
%   (avoids many workers writing to the same network directory at once).
% =========================================================================
function [boot_onsets, boot_diffs, diff_summary, boot_tsila, boot_tdrs] = ...
    runOneJob(job, dt, cp, mxi, B, scriptDir, worker_verbose, save_boot_tsila, ...
              align, extrap, truncate)

    addpath(scriptDir);   % ensure SILA_strata_hybrid_bootstrap is visible

    % Seed THIS worker's RNG for THIS job. Without this, each worker uses
    % whatever random state the pool gave it at startup, which is not
    % under client control and varies across runs. Using a fixed per-job
    % seed makes the bootstrap reproducible regardless of which worker
    % picks the job up.
    if ~isempty(job.seed)
        rng(job.seed, 'twister');
    end

    if worker_verbose
        if ~isempty(job.rep_seed_base)
            seed_str = sprintf('per-replicate base %d (shared)', job.rep_seed_base);
        elseif isempty(job.seed)
            seed_str = 'unseeded';
        else
            seed_str = sprintf('%d', job.seed);
        end
        if isempty(job.sk)
            sk_str = 'auto';
        else
            sk_str = sprintf('%.3f', job.sk);
        end
        fprintf('>>> START %s  (B=%d, save_boot_tsila=%d, seed=%s, sk=%s, extrap=%g)\n', ...
            job.label, B, save_boot_tsila, seed_str, sk_str, extrap);
    end

    [boot_onsets, boot_diffs, diff_summary, boot_tsila, boot_tdrs, ~, ~] = ...
        SILA_strata_hybrid_bootstrap( ...
            job.age, job.val, job.subid, job.strata, ...
            dt, cp, mxi, B, ...
            'sk',                   job.sk, ...
            'use_gmm',              false, ...
            'align_event',          align, ...
            'truncate_aget0',       truncate, ...
            'extrap_years',         extrap, ...
            'stratified_resample',  true, ...
            'min_stratum_subjects', 8, ...
            'save_boot_tsila',      save_boot_tsila, ...
            'verbose',              worker_verbose, ...
            'boot_ids',             job.boot_ids, ...
            'rep_seed_base',        job.rep_seed_base, ...
            'max_scans',            50);

    if worker_verbose
        fprintf('>>> END %s\n', job.label);
    end
end
