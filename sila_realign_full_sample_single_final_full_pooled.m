function sila_realign_full_sample_single_final_full_pooled()
% SILA_REALIGN_FULL_SAMPLE_SINGLE_FINAL_FULL_POOLED
%
% Point-estimate companion to sila_realign_full_sample_final_full_pooled.m,
% and the final-full-sample analogue of
% sila_realign_full_sample_single_cohort_tracer.m.
%
% Re-estimates per-subject EAOA from the existing SINGLE-PASS pooled tsila
% curve (the deterministic, non-resampled curve written by
% sila_final_full_pooled_single.m), aligning the FULL subject set to it
% with the SAME alignment behaviour as the bootstrap realign
% (align_event = 'last', dynamic extrap_years = max(adtime),
% truncate_aget0 = 'yes'). The result is a per-subject point estimate that
% sits directly alongside the realigned bootstrap ci_table for comparison.
%
% Note on extrapolation footing
% ---------------------------------------------------------------------
% Unlike the cohort/tracer single driver (which wrote its onsets with a
% FIXED extrap window, e.g. 10 yr), sila_final_full_pooled_single.m ALREADY
% estimates with extrap_years = max(tsila.adtime). So the point estimate
% here will match the driver's estaget0 values; this script's role is to
% (a) regenerate the point estimate from the SAVED curve without refitting,
% and (b) produce it through the EXACT same code path / collapse logic as
% the bootstrap realign, so the two are guaranteed consistent. Unlike the
% cohort/tracer realign, there is NO stratification and NO pooled-vs-
% stratified diff.
%
% It does NOT refit any SILA models - it only re-aligns by calling
% SILA_estimate against the existing single-pass tsila tables.
%
% Inputs
% ---------------------------------------------------------------------
%   <input_dir>/<proc>_final_pooled_single_tsila.csv
%       (written by sila_final_full_pooled_single.m). One pooled curve with
%       the native tsila columns (val, adtime, ...). No bootstrap or model
%       dimension.
%   .../data/MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv
%       (the same CSV the single / bootstrap drivers consumed)
%
% Outputs (in <input_dir>/realign_full_sample/)
% ---------------------------------------------------------------------
%   <proc>_final_pooled_single_onsets_realigned.csv
%       One row per subject. Columns: orig_subid, n_obs, estaget0.
%       A distinct '_realigned' suffix is used so this per-subject table
%       does NOT clobber the driver's richer _onsets.csv (the full
%       SILA_estimate output, one row per observation).

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% CONFIGURATION  (matches sila_final_full_pooled_single.m)
% =========================================================================
% Directory where sila_final_full_pooled_single.m wrote its _tsila.csv
% curves. NOTE: this is the single driver's output dir, which differs from
% the bootstrap driver's dir.
input_dir   = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models';
realign_dir = fullfile(input_dir, 'realign_full_sample');
if ~exist(realign_dir, 'dir'); mkdir(realign_dir); end

data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/' ...
            'MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv'];

% Must match the bootstrap realign so the point estimate sits on the same
% alignment footing. extrap_years is computed PER CURVE at alignment time
% as max(adtime) of the single tsila table (see runOneRealignSingle).
align    = 'last';
truncate = 'yes';

% Processing methods (must match the single-pass _tsila filenames)
proc_methods = { ...
    'TEMPOS-WC',   'wc'   ; ...
    'TEMPOS-COMP', 'wcwm' };

% =========================================================================
% LOAD DATA  (once) - matches sila_final_full_pooled_single.m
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
% Alignment population = the full sample for that proc (pooled-only; no
% strata filtering).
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

    stem       = sprintf('%s_final_pooled_single', proc_tag);
    tsila_file = fullfile(input_dir, [stem '_tsila.csv']);

    if ~exist(tsila_file, 'file')
        fprintf('Skipping %s: no single tsila file at %s\n', proc_tag, tsila_file);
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
    error('No jobs queued. Check inputs (did sila_final_full_pooled_single.m run?).');
end

% =========================================================================
% RUN JOBS SEQUENTIALLY
% Each job is a single SILA_estimate call against one pooled curve, so
% there is no replicate loop and no need for a parallel pool. Outputs are
% written immediately after each job runs.
% =========================================================================
fprintf('\nRunning %d realign-single jobs sequentially ...\n', nJobs);
status = repmat({'PENDING'}, 1, nJobs);
errMsg = repmat({''},        1, nJobs);
tStart = tic;

for k = 1:nJobs
    fprintf('\n----- [%d/%d] %s -----\n', k, nJobs, jobs(k).label);
    try
        onsets = runOneRealignSingle(jobs(k), align, truncate);

        stem = jobs(k).stem;
        writetable(onsets, fullfile(realign_dir, [stem '_onsets_realigned.csv']));

        status{k} = 'SUCCESS';
        n_subj = height(onsets);
        n_ok   = sum(~isnan(onsets.estaget0));
        fprintf('  [DONE %d/%d] %s : %d subjects, %d with an estimate\n', ...
                k, nJobs, jobs(k).label, n_subj, n_ok);
    catch ME
        status{k} = 'FAILED';
        errMsg{k} = ME.message;
        fprintf(2, '  [FAIL %d/%d] %s\n    %s\n', ...
                k, nJobs, jobs(k).label, ME.message);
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
% LOCAL FUNCTION: one processing-method realignment job, single-pass curve
%
% Loads the single-pass pooled tsila table, aligns the FULL subject set to
% it, and returns a per-subject onset table.
% =========================================================================
function onsets = runOneRealignSingle(job, align, truncate)

    fprintf('>>> START %s (re-aligning %d subjects to single-pass curve)\n', ...
            job.label, numel(unique(job.subid)));

    % --- Load the single-pass pooled curve -------------------------------
    st = readtable(job.tsila_file);

    % --- Per-subject scaffolding -----------------------------------------
    [usub, ~, ~] = unique(job.subid, 'stable');
    nSub = numel(usub);
    n_obs = zeros(nSub, 1);
    for q = 1:nSub
        n_obs(q) = sum(job.subid == usub(q));
    end

    estaget0 = nan(nSub, 1);

    % --- Align ALL subjects to the pooled curve --------------------------
    % extrap_years = full span of THIS curve, from threshold (adtime = 0)
    % to the end of its modelled trajectory - matching the bootstrap
    % realign and sila_final_full_pooled_single.m.
    extrap_p = max(st.adtime);
    try
        tout = SILA_estimate(st, job.age, job.val, job.subid, ...
            'align_event',    align, ...
            'extrap_years',   extrap_p, ...
            'truncate_aget0', truncate);
        tout_one = collapse_to_subject(tout, usub);
        estaget0 = tout_one.estaget0;
    catch ME
        fprintf('    align failed: %s\n', ME.message);
    end

    onsets = table(usub, n_obs, estaget0, ...
                   'VariableNames', {'orig_subid','n_obs','estaget0'});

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
