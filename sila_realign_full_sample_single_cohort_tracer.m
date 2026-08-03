function sila_realign_full_sample_single_cohort_tracer()
% SILA_REALIGN_FULL_SAMPLE_SINGLE_COHORT_TRACER
%
% Point-estimate companion to sila_realign_full_sample_cohort_tracer.m.
%
% Re-estimates per-subject EAOA from the existing SINGLE-PASS tsila
% outputs (the deterministic, non-resampled pooled + per-stratum curves
% written by sila_studycomp_strata_paired_single_cohort_tracer_trunc.m),
% using the FULL non-resampled subject set as the alignment population.
%
% Why this exists
% ---------------------------------------------------------------------
% The bootstrap realign (sila_realign_full_sample_cohort_tracer.m) aligns
% the full sample to each replicate's curves using a DYNAMIC extrapolation
% window (extrap_years = max(adtime) of the specific curve). The original
% single-pass driver, by contrast, produced its _single_onsets.csv with a
% FIXED extrap window (e.g. 10 yr). That puts the point estimate and the
% bootstrap distribution on different extrapolation footings.
%
% This script regenerates the single-run point estimate by re-aligning the
% full sample to the single-pass curves with the SAME alignment behaviour
% as the bootstrap realign (align_event = 'last', dynamic extrap_years,
% truncate_aget0 = 'yes'). The result is a _single_onsets.csv that is
% directly comparable to the realigned bootstrap's _boot_diffs.csv.
%
% It does NOT refit any SILA models. It only re-aligns by calling
% SILA_estimate against the existing single-pass tsila tables.
%
% Inputs
% ---------------------------------------------------------------------
%   <output_dir>/<proc>_<strata>_studycomp_fulldata_single_tsila.csv
%       (written by sila_studycomp_strata_paired_single_cohort_tracer_trunc.m)
%       Stacked curves with a 'model' column ('pooled' or the stratum
%       level) and the native tsila columns (val, adtime, ...). There is
%       NO bootstrap replicate dimension - one curve per model.
%   .../data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv
%       (the same CSV the single / bootstrap drivers consumed)
%
% Outputs (in <output_dir>/realign_full_sample/)
% ---------------------------------------------------------------------
% Filenames match the single-pass convention so they sit alongside the
% realigned bootstrap files and the R-side loader can read them just by
% pointing at this subfolder:
%
%   <proc>_<strata>_studycomp_fulldata_single_onsets.csv
%       One row per subject. Columns:
%         orig_subid, stratum, n_obs, estaget0_pooled, estaget0_strat,
%         diff (= strat - pooled), strat_fit_ok.
%       Mirrors the single-pass worker's onsets schema exactly, so it
%       drop-in replaces the fixed-extrap _single_onsets.csv.
%   <proc>_<strata>_studycomp_fulldata_single_diff_summary.csv
%       Stratum-level summary of |diff|. Columns:
%         stratum, n_subj, n_strat_ok, mean_diff, median_diff, sd_diff,
%         abs_mean_diff, abs_max_diff.

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% CONFIGURATION  (matches the bootstrap realign / single driver)
% =========================================================================
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc';
realign_dir = fullfile(output_dir, 'realign_full_sample');
if ~exist(realign_dir, 'dir'); mkdir(realign_dir); end

data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/' ...
            'MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv'];

% Must match the bootstrap realign so the point estimate sits on the same
% alignment footing as the realigned bootstrap distribution.
align    = 'last';
% extrap_years is computed PER CURVE at alignment time as max(adtime) of
% the specific tsila table being aligned to (see runOneRealignSingle). This
% matches the bootstrap realign: SILA_estimate fits its forward linear
% extrapolation over the full span from threshold (adtime = 0) to the end
% of that curve's modelled trajectory, rather than a fixed window.
truncate = 'yes';

% Processing methods (must match the single-pass _tsila filenames)
proc_methods = { ...
    'TEMPOS-WC',       'wc'    ; ...
    'TEMPOS-COMP',     'wcwm'  ; ...
    'Study-specific',  'study' };

strata_vars = { ...
    'cohort',  'cohort' ; ...
    'tracer',  'tracer' };

% Sentinels to drop as missing strata (same as the drivers).
missing_tokens = {'NA','N/A','#N/A','NaN','NULL','NONE','.', ...
                  'UNKNOWN','MISSING','UNK','-','--'};

% =========================================================================
% LOAD DATA  (once)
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
% BUILD JOB LIST  (one job per proc x strata, with pre-sliced data)
%
% Subject filtering MUST replicate the single / bootstrap drivers exactly,
% so the population used here is the same population those considered:
%   1. proc filter
%   2. drop rows with missing/blank/sentinel strata value
%   3. drop subjects whose strata value is inconsistent across visits
% =========================================================================
jobs = struct('label', {}, 'stem', {}, ...
              'age', {}, 'val', {}, 'subid', {}, 'strata', {}, ...
              'tsila_file', {});

for ip = 1:size(proc_methods, 1)
    proc_name = proc_methods{ip, 1};
    proc_tag  = proc_methods{ip, 2};
    tp = t(strcmp(t.proc, proc_name), :);

    for is = 1:size(strata_vars, 1)
        strata_col = strata_vars{is, 1};
        strata_tag = strata_vars{is, 2};

        % --- Step 1: row-level missing/blank/sentinel mask ---------------
        strat_raw = tp.(strata_col);
        if isnumeric(strat_raw) || islogical(strat_raw)
            keep_row  = ~isnan(double(strat_raw));
            strat_str = string(strat_raw);
        else
            strat_str = string(strat_raw);
            keep_row  = ~ismissing(strat_str) ...
                      & strlength(strip(strat_str)) > 0 ...
                      & ~ismember(upper(strip(strat_str)), upper(missing_tokens));
        end
        tps = tp(keep_row, :);

        % --- Step 2: drop subjects with conflicting strata labels --------
        if isempty(tps), continue, end
        subj_ids = unique(tps.subid);
        bad_subj = false(numel(subj_ids), 1);
        for q = 1:numel(subj_ids)
            lv = unique(string(tps.(strata_col)(tps.subid == subj_ids(q))));
            if numel(lv) ~= 1, bad_subj(q) = true; end
        end
        if any(bad_subj)
            drop_ids = subj_ids(bad_subj);
            tps = tps(~ismember(tps.subid, drop_ids), :);
        end
        if isempty(tps), continue, end

        % --- Build the job descriptor ------------------------------------
        % Use the SAME stem as the single-pass output so the regenerated
        % _single_onsets.csv drop-in replaces the fixed-extrap version.
        stem = sprintf('%s_%s_studycomp_fulldata_single', proc_tag, strata_tag);
        tsila_file = fullfile(output_dir, [stem '_tsila.csv']);

        if ~exist(tsila_file, 'file')
            fprintf('Skipping %s|%s: no single tsila file at %s\n', ...
                proc_tag, strata_tag, tsila_file);
            continue
        end

        % Strata as string column (numeric becomes 'NN' for matching)
        strata_col_str = string(tps.(strata_col));

        jb = struct();
        jb.label      = sprintf('%s | %s', proc_tag, strata_tag);
        jb.stem       = stem;
        jb.age        = tps.age;
        jb.val        = tps.val;
        jb.subid      = tps.subid;
        jb.strata     = strata_col_str;
        jb.tsila_file = tsila_file;
        jobs(end+1) = jb; %#ok<AGROW>

        fprintf('Queued %s : %d rows, %d subjects, tsila = %s\n', ...
                jb.label, height(tps), numel(unique(tps.subid)), ...
                basename(tsila_file));
    end
end

nJobs = numel(jobs);
if nJobs == 0
    error('No jobs queued. Check inputs.');
end

% =========================================================================
% RUN JOBS SEQUENTIALLY
% Each job is a handful of SILA_estimate calls (one pooled + one per
% stratum level), so there's no replicate loop and no need for a parallel
% pool. Each job's outputs are written immediately after it runs; if you
% Ctrl-C mid-way through, completed jobs are already on disk.
% =========================================================================
fprintf('\nRunning %d realign-single jobs sequentially ...\n', nJobs);
status = repmat({'PENDING'}, 1, nJobs);
errMsg = repmat({''},        1, nJobs);
tStart = tic;

for k = 1:nJobs
    fprintf('\n----- [%d/%d] %s -----\n', k, nJobs, jobs(k).label);
    try
        [onsets, diff_summary] = runOneRealignSingle(jobs(k), align, truncate);

        stem = jobs(k).stem;
        writetable(onsets,       fullfile(realign_dir, [stem '_onsets.csv']));
        writetable(diff_summary, fullfile(realign_dir, [stem '_diff_summary.csv']));

        status{k} = 'SUCCESS';
        n_subj   = height(onsets);
        n_paired = sum(onsets.strat_fit_ok);
        fprintf('  [DONE %d/%d] %s : %d subjects, %d with stratified fit\n', ...
                k, nJobs, jobs(k).label, n_subj, n_paired);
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
% LOCAL FUNCTION: one (proc, strata) realignment job, single-pass curves
%
% Loads the single-pass tsila table for this job (one pooled curve + one
% curve per stratum level, tagged by the 'model' column), aligns the FULL
% subject set against the pooled curve and against each stratum's curve,
% and returns a per-subject onset table plus a stratum-level diff summary.
% =========================================================================
function [onsets, diff_summary] = runOneRealignSingle(job, align, truncate)

    fprintf('>>> START %s (re-aligning %d subjects to single-pass curves)\n', ...
            job.label, numel(unique(job.subid)));

    % --- Load existing single-pass curves --------------------------------
    % Single-pass tsila has a 'model' column ('pooled' or the stratum
    % level) and the native tsila columns. No bootstrap dimension.
    st         = readtable(job.tsila_file);
    model_str  = string(st.model);
    model_pool = "pooled";
    strata_lvls = unique(model_str);
    strata_lvls = strata_lvls(strata_lvls ~= model_pool);
    fprintf('    %d stratum level(s) in single tsila: %s\n', ...
            numel(strata_lvls), strjoin(strata_lvls, ", "));

    % Sanity check: warn if the subject data contains stratum levels that
    % aren't in the single tsila (because the single-pass fit dropped them,
    % e.g. for min_stratum_subjects). Those subjects' stratified EAOA will
    % be NaN, which is the correct behaviour but worth flagging.
    data_lvls   = unique(job.strata);
    missing_lvl = setdiff(data_lvls, strata_lvls);
    if ~isempty(missing_lvl)
        n_lost = sum(ismember(job.strata, missing_lvl));
        fprintf(['    WARNING: %d stratum level(s) in subject data are absent ' ...
                 'from single tsila (likely dropped by min_stratum_subjects): %s\n' ...
                 '    -> %d data rows from these levels will have NaN ' ...
                 'estaget0_strat.\n'], ...
                 numel(missing_lvl), strjoin(missing_lvl, ", "), n_lost);
    end

    % --- Per-subject scaffolding -----------------------------------------
    % align_event = 'last' makes SILA_estimate use the most recent
    % observation as reference, so all rows in the returned table for a
    % single subject share the same estaget0; collapse_to_subject picks the
    % row at the latest observation to avoid double-counting.
    [usub, ~, sub_idx] = unique(job.subid, 'stable');
    nSub = numel(usub);

    % Subject -> stratum lookup (constant within subject by construction)
    sub_strata = strings(nSub, 1);
    for q = 1:nSub
        sub_strata(q) = job.strata(find(sub_idx == q, 1, 'first'));
    end

    % Per-subject observation counts (n_obs)
    n_obs = zeros(nSub, 1);
    for q = 1:nSub
        n_obs(q) = sum(job.subid == usub(q));
    end

    estaget0_pooled = nan(nSub, 1);
    estaget0_strat  = nan(nSub, 1);

    % --- POOLED: align ALL subjects to the pooled curve ------------------
    tsila_p = st(model_str == model_pool, :);
    if isempty(tsila_p)
        fprintf('    WARNING: no pooled curve in single tsila; pooled estimates will be NaN.\n');
    else
        % extrap_years = full span of THIS curve, from threshold
        % (adtime = 0) to the end of its modelled trajectory.
        extrap_p = max(tsila_p.adtime);
        try
            tout = SILA_estimate(tsila_p, job.age, job.val, job.subid, ...
                'align_event',    align, ...
                'extrap_years',   extrap_p, ...
                'truncate_aget0', truncate);
            tout_one = collapse_to_subject(tout, usub);
            estaget0_pooled = tout_one.estaget0;
        catch ME
            fprintf('    pooled align failed: %s\n', ME.message);
        end
    end

    % --- STRATIFIED: align each level's subjects to that level's curve ----
    % The stratum's curve is defined only over the value range that level's
    % data covered; a subject in level L whose last-scan value is outside
    % that range gets extrapolated by SILA_estimate's linear-window
    % extension (now over the full modelled span via dynamic extrap_years).
    for il = 1:numel(strata_lvls)
        lvl = strata_lvls(il);
        tsila_s = st(model_str == lvl, :);
        if isempty(tsila_s), continue, end
        sub_mask = sub_strata == lvl;
        if ~any(sub_mask), continue, end
        ids_in_lvl = usub(sub_mask);

        % extrap_years = full span of THIS stratum's curve.
        extrap_s = max(tsila_s.adtime);

        % Restrict input rows to subjects in this level
        row_keep = ismember(job.subid, ids_in_lvl);
        try
            tout = SILA_estimate(tsila_s, ...
                job.age(row_keep), job.val(row_keep), job.subid(row_keep), ...
                'align_event',    align, ...
                'extrap_years',   extrap_s, ...
                'truncate_aget0', truncate);
            tout_one = collapse_to_subject(tout, ids_in_lvl);
            [~, lvl_to_full] = ismember(ids_in_lvl, usub);
            estaget0_strat(lvl_to_full) = tout_one.estaget0;
        catch ME
            fprintf('    %s align failed: %s\n', lvl, ME.message);
        end
    end

    % --- Per-subject onset table -----------------------------------------
    % strat_fit_ok is true when BOTH the pooled and the stratum curve
    % produced a usable estimate for this subject (matches the bootstrap
    % realign and single-pass conventions).
    diff_col     = estaget0_strat - estaget0_pooled;
    strat_fit_ok = ~isnan(diff_col);

    onsets = table(usub, sub_strata, n_obs, ...
                   estaget0_pooled, estaget0_strat, diff_col, strat_fit_ok, ...
                   'VariableNames', {'orig_subid','stratum','n_obs', ...
                                     'estaget0_pooled','estaget0_strat', ...
                                     'diff','strat_fit_ok'});

    % --- Stratum-level diff summary --------------------------------------
    % One row per stratum level present in the subject data.
    ds_lvls = unique(sub_strata, 'stable');
    nL = numel(ds_lvls);
    ds_stratum   = ds_lvls;
    ds_n_subj    = zeros(nL, 1);
    ds_n_ok      = zeros(nL, 1);
    ds_mean      = nan(nL, 1);
    ds_median    = nan(nL, 1);
    ds_sd        = nan(nL, 1);
    ds_abs_mean  = nan(nL, 1);
    ds_abs_max   = nan(nL, 1);
    for il = 1:nL
        m = sub_strata == ds_lvls(il);
        ds_n_subj(il) = sum(m);
        d = diff_col(m & strat_fit_ok);
        ds_n_ok(il)   = numel(d);
        if ~isempty(d)
            ds_mean(il)     = mean(d);
            ds_median(il)   = median(d);
            ds_sd(il)       = std(d);
            ds_abs_mean(il) = mean(abs(d));
            ds_abs_max(il)  = max(abs(d));
        end
    end

    diff_summary = table(ds_stratum, ds_n_subj, ds_n_ok, ...
        ds_mean, ds_median, ds_sd, ds_abs_mean, ds_abs_max, ...
        'VariableNames', {'stratum','n_subj','n_strat_ok', ...
        'mean_diff','median_diff','sd_diff','abs_mean_diff','abs_max_diff'});

    fprintf('>>> END %s\n', job.label);
end


% =========================================================================
% LOCAL HELPER: collapse SILA_estimate's per-(subject, age) output to one
% row per subject. align_event = 'last' makes all rows for the same subject
% share the same estaget0, so we take one row per subject at the latest
% observation. Subjects missing from tout get NaN.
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
