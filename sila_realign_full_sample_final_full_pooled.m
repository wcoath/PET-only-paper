function sila_realign_full_sample_final_full_pooled()
% SILA_REALIGN_FULL_SAMPLE_FINAL_FULL_POOLED
%
% Final-full-sample analogue of sila_realign_full_sample_cohort_tracer.m,
% adapted for the POOLED (non-stratified) bootstrap produced by
% sila_final_full_pooled_bootstrap.m.
%
% Re-estimates per-subject EAOA from the existing pooled bootstrap tsila
% curves, using the FULL non-resampled subject set as the alignment
% population for EVERY replicate. Each subject ends up with exactly B
% (= number of successful replicates) estimates - one per replicate -
% regardless of whether they were in the resample that trained that
% replicate's model.
%
% Rationale
% ---------------------------------------------------------------------
% SILA_GMM_hybrid_bootstrap_light.m computes per-subject EAOA by aligning
% the RESAMPLED (and noised) set of subjects to each replicate's curve.
% That entangles two sources of uncertainty:
%   (a) which subjects exist in the analysis (population resampling)
%   (b) which model we fit (training-set resampling)
% and gives different subjects different numbers of bootstrap estimates
% (a subject resampled into 700 of 1000 replicates has a CI from ~700
% estimates; one in 500 has a CI from ~500). This script holds the
% alignment set fixed (the real full sample) and varies only the model,
% so every subject has exactly B paired estimates and the CIs are
% directly comparable across subjects.
%
% Unlike the cohort/tracer realign, there is NO stratification and NO
% pooled-vs-stratified comparison here: each replicate has a single
% pooled curve, so we align the full sample to that one curve.
%
% This script does NOT refit any SILA models. It only re-aligns by
% calling SILA_estimate against the existing boot_tsila tables.
%
% Inputs
% ---------------------------------------------------------------------
%   <output_dir>/<proc>_final_pooled_bootstrap_boot_tsila.csv
%       (written by sila_final_full_pooled_bootstrap.m). Stacked pooled
%       curves with a 'bootstrap' replicate id and the native tsila
%       columns (val, adtime, ...). There is NO 'model' column.
%   .../data/MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv
%       (the same CSV the single / bootstrap drivers consumed)
%
% Outputs (in <output_dir>/realign_full_sample/)
% ---------------------------------------------------------------------
% Filenames match the bootstrap driver convention so downstream loaders
% read them unchanged just by re-pointing at this subfolder:
%
%   <proc>_final_pooled_bootstrap_boot_onsets.csv
%       Long table: one row per (orig_subid, bootstrap). Columns:
%         orig_subid, estaget0, bootstrap.
%       (Same schema as SILA_GMM_hybrid_bootstrap_light's boot_onsets, but
%        every subject is present in every replicate.)
%   <proc>_final_pooled_bootstrap_ci_table.csv
%       Per-subject 95% CI summary across the B replicates. Columns:
%         orig_subid, n_obs, mean, median, lower, upper, ci_length, n_rep.
%       (Same schema as the bootstrap ci_table, plus n_rep so it is easy
%        to confirm every subject received the full set of replicates.)
%
% The boot_tsila / boot_tdrs curves themselves are NOT regenerated - they
% are the quantities being aligned to and do not change under this
% re-alignment.

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% Path holding SILA core functions (SILA_estimate.m etc). Passed to each
% worker so SILA_estimate is visible on the worker process (workers do not
% inherit client paths added at runtime).
silaPath = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main';

% =========================================================================
% CONFIGURATION  (matches sila_final_full_pooled_bootstrap.m)
% =========================================================================
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_bootstrap';
realign_dir = fullfile(output_dir, 'realign_full_sample');
if ~exist(realign_dir, 'dir'); mkdir(realign_dir); end

data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/' ...
            'MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv'];

% Must match the single / bootstrap drivers so the same alignment
% behaviour applies. align_event = 'last' aligns each subject using their
% most recent scan. extrap_years is computed PER CURVE at alignment time
% as max(adtime) of the replicate's tsila table (see runOneRealign), so
% SILA_estimate fits its forward linear extrapolation over the full span
% from threshold (adtime = 0) to the end of that curve's trajectory -
% exactly as sila_final_full_pooled_single.m / _bootstrap.m do.
align    = 'last';
truncate = 'yes';

nWorkers = 2;   % one worker per processing method

% Processing methods (must match the boot_tsila filenames)
proc_methods = { ...
    'TEMPOS-WC',   'wc'   ; ...
    'TEMPOS-COMP', 'wcwm' };

% =========================================================================
% LOAD DATA  (once, in client) - matches sila_final_full_pooled_single.m
% =========================================================================
fprintf('Loading source data: %s\n', data_csv);
t = readtable(data_csv);
t = t(t.drop_flag == 0, :);
t = t(:, {'subid','pet_age','cl','tracer','cohort','proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');
fprintf('  %d rows, %d unique subjects (across all procs)\n', ...
        height(t), numel(unique(t.subid)));

% =========================================================================
% BUILD JOB LIST  (one job per processing method, with pre-sliced data)
%
% The alignment population is simply the full sample for that proc - the
% same population sila_final_full_pooled_bootstrap.m bootstrapped. No
% strata filtering (this analysis is pooled-only).
% =========================================================================
jobs = struct('label', {}, 'stem', {}, ...
              'age', {}, 'val', {}, 'subid', {}, 'tsila_file', {});

for ip = 1:size(proc_methods, 1)
    proc_name = proc_methods{ip, 1};
    proc_tag  = proc_methods{ip, 2};
    tp = t(strcmp(t.proc, proc_name), :);

    if isempty(tp)
        fprintf('Skipping %s: no rows with proc == "%s".\n', proc_tag, proc_name);
        continue
    end

    % Use the SAME stem as the bootstrap driver output so the regenerated
    % files drop-in alongside (or replace, from this subfolder) the driver's.
    stem       = sprintf('%s_final_pooled_bootstrap', proc_tag);
    tsila_file = fullfile(output_dir, [stem '_boot_tsila.csv']);

    if ~exist(tsila_file, 'file')
        fprintf('Skipping %s: no boot_tsila file at %s\n', proc_tag, tsila_file);
        continue
    end

    jb = struct();
    jb.label      = proc_tag;
    jb.stem       = stem;
    jb.age        = tp.age;
    jb.val        = tp.val;
    jb.subid      = tp.subid;
    jb.tsila_file = tsila_file;
    jobs(end+1) = jb; %#ok<AGROW>

    fprintf('Queued %s : %d rows, %d subjects, tsila = %s\n', ...
            jb.label, height(tp), numel(unique(tp.subid)), basename(tsila_file));
end

nJobs = numel(jobs);
if nJobs == 0
    error('No jobs queued. Check inputs (did sila_final_full_pooled_bootstrap.m run?).');
end

% =========================================================================
% PARALLEL EXECUTION
% =========================================================================
fprintf('\nLaunching %d realignment jobs on up to %d workers ...\n', nJobs, nWorkers);
pool = gcp('nocreate');
if isempty(pool); pool = parpool(min(nWorkers, nJobs)); end

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir); scriptDir = pwd; end

futures(1:nJobs) = parallel.FevalFuture;
for k = 1:nJobs
    futures(k) = parfeval(@runOneRealign, 2, jobs(k), ...
                          align, truncate, scriptDir, silaPath);
end

% =========================================================================
% HARVEST OUTPUTS  (write CSVs as each job finishes)
% =========================================================================
status = repmat({'PENDING'}, 1, nJobs);
errMsg = repmat({''},        1, nJobs);
nDone  = 0;
tStart = tic;

while nDone < nJobs
    [k, boot_onsets, ci_table] = fetchNext(futures, 30);
    if isempty(k)
        nRun = sum(strcmp({futures.State}, 'running'));
        nQ   = sum(strcmp({futures.State}, 'queued'));
        fprintf('  ... still working: %d done, %d running, %d queued (%.0f s)\n', ...
                nDone, nRun, nQ, toc(tStart));
        continue
    end
    nDone = nDone + 1;

    diaryText = futures(k).Diary;
    if ~isempty(strtrim(diaryText))
        fprintf('\n----- worker log: %s -----\n%s', jobs(k).label, diaryText);
        if ~endsWith(diaryText, newline); fprintf('\n'); end
        fprintf('----- end worker log: %s -----\n', jobs(k).label);
    end

    if isempty(futures(k).Error)
        try
            stem = jobs(k).stem;
            writetable(boot_onsets, fullfile(realign_dir, [stem '_boot_onsets.csv']));
            writetable(ci_table,    fullfile(realign_dir, [stem '_ci_table.csv']));
            status{k} = 'SUCCESS';
            fprintf('  [DONE %d/%d] %s : %d subjects x %d reps written\n', ...
                    nDone, nJobs, jobs(k).label, ...
                    numel(unique(boot_onsets.orig_subid)), ...
                    numel(unique(boot_onsets.bootstrap)));
        catch ME
            status{k} = 'FAILED';
            errMsg{k} = ME.message;
            fprintf('  [FAIL %d/%d] %s : writing outputs failed: %s\n', ...
                    nDone, nJobs, jobs(k).label, ME.message);
        end
    else
        status{k} = 'FAILED';
        errMsg{k} = futures(k).Error.message;
        fprintf('  [FAIL %d/%d] %s : %s\n', ...
                nDone, nJobs, jobs(k).label, errMsg{k});
    end
end

% =========================================================================
% SUMMARY
% =========================================================================
fprintf('\n========== SUMMARY ==========\n');
fprintf('Total wall-clock time: %.1f s\n', toc(tStart));
fprintf('Succeeded: %d / %d\n', sum(strcmp(status, 'SUCCESS')), nJobs);
fprintf('Failed:    %d / %d\n', sum(strcmp(status, 'FAILED')),  nJobs);
if any(strcmp(status, 'FAILED'))
    fprintf('\n--- Failure details ---\n');
    for k = 1:nJobs
        if strcmp(status{k}, 'FAILED')
            fprintf('  [%s] %s\n', jobs(k).label, errMsg{k});
        end
    end
end
fprintf('\nOutputs in: %s\n', realign_dir);

end % ===================== MAIN FUNCTION END =============================


% =========================================================================
% LOCAL FUNCTION: one processing-method realignment job
%
% Loads the existing boot_tsila table for this job, walks every bootstrap
% replicate, and aligns the FULL subject set against that replicate's
% pooled curve. Returns per-replicate-per-subject onsets (long) and a
% per-subject CI summary across replicates.
% =========================================================================
function [boot_onsets, ci_table] = runOneRealign(job, align, truncate, ...
                                                  scriptDir, silaPath)

    addpath(scriptDir);
    addpath(silaPath);

    fprintf('>>> START %s (re-aligning %d subjects to existing pooled curves)\n', ...
            job.label, numel(unique(job.subid)));

    % --- Load existing curves --------------------------------------------
    % boot_tsila has the native tsila columns plus a 'bootstrap' replicate
    % id (1..B for successful replicates). There is NO 'model' column - the
    % final full analysis is pooled-only.
    bt   = readtable(job.tsila_file);
    reps = unique(bt.bootstrap);
    reps = reps(reps ~= 0);   % defensive: boot_tsila should not contain the
                              % original (bootstrap == 0) curve, but drop it
                              % if present.
    nRep = numel(reps);
    fprintf('    %d replicate curve(s) in boot_tsila\n', nRep);

    % --- Pre-group boot_tsila by bootstrap replicate ---------------------
    % Logical filtering bt(bt.bootstrap == b, :) on every replicate is O(N)
    % per call where N is the full boot_tsila row count (large for B=1000).
    % Pre-grouping once into a containers.Map keyed by the replicate id
    % reduces per-call lookup to O(1).
    [ukeys, ~, kidx] = unique(bt.bootstrap);
    bt_group = containers.Map('KeyType', 'double', 'ValueType', 'any');
    for g = 1:numel(ukeys)
        bt_group(ukeys(g)) = bt(kidx == g, :);
    end

    % --- Per-subject scaffolding -----------------------------------------
    % align_event = 'last' makes SILA_estimate use the most recent
    % observation as reference, so all rows for a single subject share the
    % same estaget0; collapse_to_subject picks the latest-age row.
    [usub, ~, ~] = unique(job.subid, 'stable');
    nSub = numel(usub);

    % Per-subject observation counts (n_obs)
    n_obs = zeros(nSub, 1);
    for q = 1:nSub
        n_obs(q) = sum(job.subid == usub(q));
    end

    % Pre-allocate output buffer (subjects x replicates). NaN means
    % "no estimate this replicate" (alignment failed for this curve).
    estaget0_mat = nan(nSub, nRep);

    % --- Align every subject against every replicate's pooled curve ------
    t_start = tic;
    for r = 1:nRep
        b       = reps(r);
        tsila_b = bt_group(b);

        % extrap_years = full span of THIS curve, from threshold
        % (adtime = 0) to the end of its modelled trajectory.
        extrap_b = max(tsila_b.adtime);
        try
            tout = SILA_estimate(tsila_b, job.age, job.val, job.subid, ...
                'align_event',    align, ...
                'extrap_years',   extrap_b, ...
                'truncate_aget0', truncate);
            tout_one = collapse_to_subject(tout, usub);
            estaget0_mat(:, r) = tout_one.estaget0;
        catch ME
            if r <= 3
                fprintf('    rep %d align failed: %s\n', b, ME.message);
            end
        end

        if mod(r, 100) == 0
            fprintf('    rep %d / %d (%.1f s)\n', r, nRep, toc(t_start));
        end
    end

    % --- Pack long-format boot_onsets ------------------------------------
    % Matches SILA_GMM_hybrid_bootstrap_light's boot_onsets schema:
    % [orig_subid, estaget0, bootstrap].
    fprintf('    packing outputs (%d subjects x %d reps = %d rows)\n', ...
            nSub, nRep, nSub * nRep);
    orig_subid_col = repmat(usub,     nRep, 1);
    estaget0_col   = reshape(estaget0_mat, [], 1);
    bootstrap_col  = repelem(reps(:), nSub);
    boot_onsets = table(orig_subid_col, estaget0_col, bootstrap_col, ...
                        'VariableNames', {'orig_subid','estaget0','bootstrap'});

    % --- Per-subject CI summary across replicates ------------------------
    % Matches the bootstrap ci_table schema, plus n_rep (number of
    % replicates that yielded a finite estimate for this subject - should
    % be ~nRep for all subjects because alignment uses the full sample).
    fprintf('    building per-subject CI summary\n');
    ci_n_rep  = sum(~isnan(estaget0_mat), 2);
    ci_mean   = mean(estaget0_mat,   2, 'omitnan');
    ci_median = median(estaget0_mat, 2, 'omitnan');
    ci_lower  = quantile(estaget0_mat, 0.025, 2);
    ci_upper  = quantile(estaget0_mat, 0.975, 2);
    ci_len    = ci_upper - ci_lower;

    ci_table = table(usub, n_obs, ci_mean, ci_median, ci_lower, ci_upper, ...
                     ci_len, ci_n_rep, ...
                     'VariableNames', {'orig_subid','n_obs','mean','median', ...
                                       'lower','upper','ci_length','n_rep'});

    fprintf('>>> END %s\n', job.label);
end


% =========================================================================
% LOCAL HELPER: collapse SILA_estimate's per-(subject, age) output to one
% row per subject. align_event = 'last' makes all rows for the same
% subject share the same estaget0, so we take one row per subject at the
% latest observation. Subjects missing from tout get NaN.
% =========================================================================
function tone = collapse_to_subject(tout, canonical_ids)
    [~, ia] = unique(tout.subid, 'last');
    tflat = tout(ia, {'subid','estaget0'});
    [tf, loc] = ismember(canonical_ids, tflat.subid);
    tone = table();
    tone.subid    = canonical_ids;
    tone.estaget0 = nan(numel(canonical_ids), 1);
    tone.estaget0(tf) = tflat.estaget0(loc(tf));
end

% =========================================================================
% LOCAL HELPER: filename without directory.
% =========================================================================
function b = basename(p)
    [~, name, ext] = fileparts(p);
    b = [name, ext];
end
