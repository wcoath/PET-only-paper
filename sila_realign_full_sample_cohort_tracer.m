function sila_realign_full_sample_cohort_tracer()
% SILA_REALIGN_FULL_SAMPLE_COHORT_TRACER
%
% Re-estimates per-subject EAOA from existing bootstrap tsila outputs,
% using the FULL non-resampled subject set as the alignment population
% for every replicate. Each subject ends up with exactly B (=1000)
% paired pooled/stratified estimates - one per replicate - regardless
% of whether they were in the resample that trained that replicate's
% model.
%
% Rationale
% ---------------------------------------------------------------------
% The existing paired bootstrap (sila_studycomp_strata_paired_bootstrap
% _cohort_tracer_trunc.m + SILA_strata_hybrid_bootstrap.m) computes
% per-subject EAOA estimates by aligning the RESAMPLED set of subjects
% to each replicate's pooled and stratified curves. That entangles two
% sources of uncertainty:
%   (a) which subjects exist in the analysis (resampling of population)
%   (b) which model we fit (resampling of training set)
% and gives different subjects different numbers of bootstrap-derived
% estimates (a subject appearing in 700 of 1000 replicates has a CI
% from 700 estimates; another in 500 has a CI from 500).
%
% For the Aim-3 question "is the pooled model giving systematically
% different EAOAs from the stratified one in OUR subject population?",
% the cleaner inference holds the alignment set fixed (the real full
% sample) and varies only the model. Then every subject has exactly B
% paired estimates and the CIs are directly comparable across subjects.
%
% This script does NOT refit any SILA models. It only re-aligns by
% calling SILA_estimate against the existing boot_tsila tables.
% Inputs
% ---------------------------------------------------------------------
%   <output_dir>/<proc>_<strata>_studycomp_fulldata_paired_boot_tsila.csv
%       (written by sila_studycomp_strata_paired_bootstrap_cohort_tracer_trunc.m)
%   .../data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv
%       (the same CSV the bootstrap driver consumed)
%
% Outputs (in <output_dir>/realign_full_sample/)
% ---------------------------------------------------------------------
% Filenames match the ORIGINAL bootstrap convention so the R-side
% load_comparison() reads them unchanged just by re-pointing boot_dir
% at this subfolder:
%
%   <proc>_<strata>_studycomp_fulldata_paired_boot_diffs.csv
%       Long table: one row per (orig_subid, bootstrap). Columns:
%         bootstrap, orig_subid, stratum, estaget0_pooled,
%         estaget0_strat, diff, strat_fit_ok.
%   <proc>_<strata>_studycomp_fulldata_paired_diff_summary.csv
%       Per-subject summary across the B replicates with the same
%       column set as the original bootstrap's diff_summary
%       (orig_subid, stratum, n_obs, n_rep_paired, mean_pooled,
%       mean_strat, mean_diff, median_diff, sd_diff, diff_lo,
%       diff_hi, p_two_sided, materially_different).
%
% The single-run companion files (_single_*.csv) and boot_tsila/boot_tdrs
% files are NOT regenerated. Those represent quantities (full-sample
% point estimate; modelled curves) that don't change under this
% re-alignment. To get the R-side single-run join working, either:
%   (a) copy the existing _single_* files into the realign_full_sample
%       subfolder, OR
%   (b) keep boot_dir pointed at the parent and run a second R-side
%       loader that overrides only the diff_summary + boot_diffs paths.

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% CONFIGURATION  (matches the bootstrap driver as closely as possible)
% =========================================================================
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc';
realign_dir = fullfile(output_dir, 'realign_full_sample');
if ~exist(realign_dir, 'dir'); mkdir(realign_dir); end

data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/' ...
            'MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv'];

% These must match the bootstrap driver so the same alignment behaviour
% applies. align_event = 'last' means SILA_estimate aligns each subject
% to the curve using their MOST RECENT scan; that's already what
% boot_diffs in the original outputs used.
align    = 'last';
% extrap_years is NO LONGER a fixed constant. It is computed per curve at
% alignment time as max(adtime) of the specific tsila table being aligned
% to (see runOneRealign). This makes SILA_estimate fit its forward linear
% extrapolation over the full span from threshold (adtime = 0) to the end
% of that curve's modelled trajectory, rather than a fixed window (e.g. 10 yr).
truncate = 'yes';  % matches bootstrap driver

nWorkers = 6;

% Processing methods (must match the boot_tsila filenames)
proc_methods = { ...
    'TEMPOS-WC',       'wc'    ; ...
    'TEMPOS-COMP',     'wcwm'  ; ...
    'Study-specific',  'study' };

strata_vars = { ...
    'cohort',  'cohort' ; ...
    'tracer',  'tracer' };

% Sentinels to drop as missing strata (same as bootstrap driver).
missing_tokens = {'NA','N/A','#N/A','NaN','NULL','NONE','.', ...
                  'UNKNOWN','MISSING','UNK','-','--'};

% =========================================================================
% LOAD DATA  (once, in client)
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
% Subject filtering MUST replicate the bootstrap driver exactly, so the
% population used here is the same population the bootstrap considered.
% The original driver does the following per (proc, strata):
%   1. proc filter
%   2. drop rows with missing/blank/sentinel strata value
%   3. drop subjects whose strata value is inconsistent across visits
% We replicate steps 1-3 here. Subjects that DIDN'T survive these
% filters in the bootstrap weren't in the bootstrap's training or
% alignment - they shouldn't appear here either.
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
        % Use the SAME stem as the original bootstrap output so the
        % R-side load_comparison() can read these realigned files
        % unchanged by just pointing boot_dir at realign_full_sample/.
        stem = sprintf('%s_%s_studycomp_fulldata_paired', proc_tag, strata_tag);
        tsila_file = fullfile(output_dir, [stem '_boot_tsila.csv']);

        if ~exist(tsila_file, 'file')
            fprintf('Skipping %s|%s: no boot_tsila file at %s\n', ...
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
% PARALLEL EXECUTION
% =========================================================================
fprintf('\nLaunching %d realignment jobs on %d workers ...\n', nJobs, nWorkers);
pool = gcp('nocreate');
if isempty(pool); parpool(nWorkers); end

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir); scriptDir = pwd; end

futures(1:nJobs) = parallel.FevalFuture;
for k = 1:nJobs
    futures(k) = parfeval(@runOneRealign, 2, jobs(k), ...
                          align, truncate, scriptDir);
end

% =========================================================================
% HARVEST OUTPUTS  (write CSVs as each job finishes)
% =========================================================================
status = repmat({'PENDING'}, 1, nJobs);
errMsg = repmat({''},        1, nJobs);
nDone  = 0;
tStart = tic;

while nDone < nJobs
    [k, boot_diffs, diff_summary] = fetchNext(futures, 30);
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
            writetable(boot_diffs,   fullfile(realign_dir, [stem '_boot_diffs.csv']));
            writetable(diff_summary, fullfile(realign_dir, [stem '_diff_summary.csv']));
            status{k} = 'SUCCESS';
            fprintf('  [DONE %d/%d] %s : %d subjects x %d reps written\n', ...
                    nDone, nJobs, jobs(k).label, ...
                    numel(unique(boot_diffs.orig_subid)), ...
                    numel(unique(boot_diffs.bootstrap)));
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
fprintf('Outputs in: %s\n', realign_dir);

end % ===================== MAIN FUNCTION END =============================


% =========================================================================
% LOCAL FUNCTION: one (proc, strata) realignment job
%
% Loads the existing boot_tsila table for this job, walks every
% bootstrap replicate, aligns the FULL subject set against that
% replicate's pooled curve and against each stratum's curve. Returns
% per-replicate-per-subject diffs and a per-subject summary.
% =========================================================================
function [boot_diffs, diff_summary] = runOneRealign(job, align, ...
                                                    truncate, scriptDir)

    addpath(scriptDir);

    fprintf('>>> START %s (re-aligning %d subjects to existing curves)\n', ...
            job.label, numel(unique(job.subid)));

    % --- Load existing curves --------------------------------------------
    bt = readtable(job.tsila_file);
    % SILA_estimate expects the tsila columns (val, adtime, ...). The
    % bootstrap added a 'bootstrap' replicate id and a 'model' tag (the
    % string "pooled" for pooled fits or the stratum name for stratum
    % fits). We use these to slice the table per (b, model).
    reps        = unique(bt.bootstrap);
    model_pool  = "pooled";
    strata_lvls = unique(string(bt.model));
    strata_lvls = strata_lvls(strata_lvls ~= model_pool);
    fprintf('    %d replicates, %d stratum levels in boot_tsila: %s\n', ...
            numel(reps), numel(strata_lvls), strjoin(strata_lvls, ", "));

    % Sanity check: warn if the subject data contains stratum levels
    % that aren't in boot_tsila (because the original bootstrap fit
    % dropped them, e.g. for min_stratum_subjects). Those subjects'
    % stratified EAOA will be NaN in every replicate, which is the
    % correct behaviour but worth flagging up front.
    data_lvls   = unique(job.strata);
    missing_lvl = setdiff(data_lvls, strata_lvls);
    if ~isempty(missing_lvl)
        n_lost = sum(ismember(job.strata, missing_lvl));
        fprintf(['    WARNING: %d stratum level(s) in subject data are absent ' ...
                 'from boot_tsila (likely dropped by min_stratum_subjects): %s\n' ...
                 '    -> %d data rows from these levels will have NaN ' ...
                 'estaget0_strat in every replicate.\n'], ...
                 numel(missing_lvl), strjoin(missing_lvl, ", "), n_lost);
    end

    % --- Pre-group boot_tsila by (bootstrap, model) ---------------------
    % Logical filtering bt(bt.bootstrap == b & string(bt.model) == lvl, :)
    % on every replicate-level iteration is O(N) per call where N is
    % the full boot_tsila row count (millions for B = 1000). With 1000
    % reps x (1 pooled + ~3 strata) = 4000 calls, that's a multi-hour
    % bottleneck even though the per-curve table is small. Pre-grouping
    % once into a containers.Map keyed by "<b>|<model>" reduces per-call
    % lookup to O(1) and brings total walk time under a minute.
    fprintf('    pre-grouping boot_tsila by (bootstrap, model) ...\n');
    bt_model_str = string(bt.model);
    keys_all     = strings(height(bt), 1);
    for i = 1:height(bt)
        keys_all(i) = sprintf("%g|%s", bt.bootstrap(i), bt_model_str(i));
    end
    [unique_keys, ~, key_idx] = unique(keys_all, 'stable');
    bt_group = containers.Map('KeyType','char','ValueType','any');
    for g = 1:numel(unique_keys)
        bt_group(char(unique_keys(g))) = bt(key_idx == g, :);
    end
    fprintf('    grouped into %d (bootstrap x model) blocks\n', numel(unique_keys));

    % --- Build per-subject scaffolding -----------------------------------
    % SILA_estimate is called once per (replicate, model) and returns one
    % row per (subject, observation), so we summarise to one row per
    % subject within each call. align_event = 'last' makes SILA_estimate
    % use the most recent observation as reference, so all rows in the
    % returned table for a single subject share the same estaget0; we
    % pick the row at the maximum age to avoid double-counting.
    [usub, ~, sub_idx] = unique(job.subid, 'stable');
    nSub = numel(usub);

    % Subject -> stratum lookup (constant within subject by construction)
    sub_strata = strings(nSub, 1);
    for q = 1:nSub
        sub_strata(q) = job.strata(find(sub_idx == q, 1, 'first'));
    end

    % Pre-allocate output buffers (subjects x replicates). NaN means
    % "no estimate this replicate" (the curve for this model in this
    % replicate was absent or alignment failed).
    nRep = numel(reps);
    estaget0_pooled = nan(nSub, nRep);
    estaget0_strat  = nan(nSub, nRep);

    % --- Align every subject against every replicate's pooled curve ------
    t_start = tic;
    for r = 1:nRep
        b = reps(r);

        % POOLED ----------------------------------------------------------
        key_p = sprintf('%g|%s', b, model_pool);
        if isKey(bt_group, key_p)
            tsila_p = bt_group(key_p);
            % extrap_years = full span of THIS curve, from threshold
            % (adtime = 0) to the end of its modelled trajectory.
            extrap_p = max(tsila_p.adtime);
            try
                tout = SILA_estimate(tsila_p, job.age, job.val, job.subid, ...
                    'align_event',    align, ...
                    'extrap_years',   extrap_p, ...
                    'truncate_aget0', truncate);
                % Collapse to one row per subject (last-age row).
                tout_one = collapse_to_subject(tout, usub);
                estaget0_pooled(:, r) = tout_one.estaget0;
            catch ME
                if r <= 3
                    fprintf('    rep %d pooled align failed: %s\n', b, ME.message);
                end
            end
        end

        % STRATIFIED ------------------------------------------------------
        % For each stratum level L, align ONLY subjects whose stratum is L
        % to that stratum's replicate-b curve. The stratum's curve is
        % defined only over the value range that level's data covered; a
        % subject in level L whose last-scan value is outside that range
        % gets extrapolated by SILA_estimate's linear-window extension.
        for il = 1:numel(strata_lvls)
            lvl = strata_lvls(il);
            key_s = sprintf('%g|%s', b, lvl);
            if ~isKey(bt_group, key_s), continue, end
            tsila_s = bt_group(key_s);
            sub_mask = sub_strata == lvl;
            if ~any(sub_mask), continue, end
            ids_in_lvl = usub(sub_mask);
            % extrap_years = full span of THIS stratum's curve, from
            % threshold (adtime = 0) to the end of its modelled trajectory.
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
                % Place into the full nSub x nRep matrix at the right rows
                [~, lvl_to_full] = ismember(ids_in_lvl, usub);
                estaget0_strat(lvl_to_full, r) = tout_one.estaget0;
            catch ME
                if r <= 3
                    fprintf('    rep %d %s align failed: %s\n', b, lvl, ME.message);
                end
            end
        end

        if mod(r, 100) == 0
            fprintf('    rep %d / %d (%.1f s)\n', r, nRep, toc(t_start));
        end
    end

    % --- Pack into long-format boot_diffs --------------------------------
    fprintf('    packing outputs (%d subjects x %d reps = %d rows)\n', ...
            nSub, nRep, nSub * nRep);

    orig_subid    = repmat(usub,        nRep, 1);
    bootstrap_col = repelem(reps(:),    nSub);
    stratum_col   = repmat(sub_strata,  nRep, 1);
    pooled_col    = reshape(estaget0_pooled, [], 1);
    strat_col     = reshape(estaget0_strat,  [], 1);
    diff_col      = strat_col - pooled_col;
    % strat_fit_ok mirrors the original boot_diffs column: true when
    % both the pooled and the stratum curve produced a usable estimate
    % for this (subject, replicate). Downstream code filters on this.
    strat_fit_ok  = ~isnan(diff_col);

    boot_diffs = table(bootstrap_col, orig_subid, stratum_col, ...
                       pooled_col, strat_col, diff_col, strat_fit_ok, ...
                       'VariableNames', {'bootstrap','orig_subid','stratum', ...
                                         'estaget0_pooled','estaget0_strat', ...
                                         'diff','strat_fit_ok'});

    % --- Per-subject summary --------------------------------------------
    % Match the column set produced by SILA_strata_hybrid_bootstrap's
    % diff_summary exactly, so the existing R-side load_comparison() and
    % downstream analyses can read this file with no modifications. The
    % only conceptual change is what's INSIDE the columns: here every
    % subject contributes to every replicate (alignment was done on the
    % full sample), so n_rep_paired is essentially the same for all
    % subjects, modulo replicates where a curve was unavailable.
    fprintf('    building per-subject summary\n');
    ds_subid    = usub;
    ds_stratum  = sub_strata;
    % n_obs is the number of original (age, val) rows per subject in
    % this proc's data. Counted from the job's age/val/subid vectors.
    ds_nobs     = zeros(nSub, 1);
    for q = 1:nSub
        ds_nobs(q) = sum(job.subid == usub(q));
    end
    diff_mat = estaget0_strat - estaget0_pooled;
    % Valid replicates per subject: ones where BOTH the pooled and the
    % stratum curve produced an estimate (i.e. diff is finite).
    ds_nrep  = sum(~isnan(diff_mat), 2);
    ds_mp    = mean(estaget0_pooled, 2, 'omitnan');
    ds_ms    = mean(estaget0_strat,  2, 'omitnan');
    ds_md    = mean(diff_mat,        2, 'omitnan');
    ds_medd  = median(diff_mat,      2, 'omitnan');
    ds_sdd   = std(diff_mat, 0, 2, 'omitnan');
    ds_lo    = quantile(diff_mat, 0.025, 2);
    ds_hi    = quantile(diff_mat, 0.975, 2);
    % Two-sided p approximation: 2 * min(P(diff > 0), P(diff < 0)),
    % matching the original implementation.
    ds_p   = nan(nSub, 1);
    ds_mat = false(nSub, 1);
    for q = 1:nSub
        d_q = diff_mat(q, :);
        d_q = d_q(~isnan(d_q));
        if numel(d_q) >= 2
            fp = mean(d_q > 0);
            fn = mean(d_q < 0);
            ds_p(q)   = min(1, 2 * min(fp, fn));
            ds_mat(q) = (ds_lo(q) > 0) || (ds_hi(q) < 0);
        end
    end

    diff_summary = table(ds_subid, ds_stratum, ds_nobs, ds_nrep, ...
        ds_mp, ds_ms, ds_md, ds_medd, ds_sdd, ds_lo, ds_hi, ds_p, ds_mat, ...
        'VariableNames', {'orig_subid','stratum','n_obs','n_rep_paired', ...
        'mean_pooled','mean_strat','mean_diff','median_diff','sd_diff', ...
        'diff_lo','diff_hi','p_two_sided','materially_different'});

    fprintf('>>> END %s\n', job.label);
end

% =========================================================================
% LOCAL HELPER: collapse SILA_estimate's per-(subject, age) output to
% one row per subject. align_event = 'last' makes all rows for the
% same subject share the same estaget0, so we just take the first
% encountered per subject in the canonical subject order.
% =========================================================================
function tone = collapse_to_subject(tout, canonical_ids)
    % SILA_estimate sorts by (subid, age) internally; estaget0 is constant
    % within subject under align_event = 'last'. Take one row per subject
    % at the latest observation for each.
    [~, ia] = unique(tout.subid, 'last');
    tflat = tout(ia, {'subid','estaget0'});
    % Reorder to match canonical_ids; subjects missing from tout get NaN.
    [tf, loc] = ismember(canonical_ids, tflat.subid);
    tone = table();
    tone.subid    = canonical_ids;
    tone.estaget0 = nan(numel(canonical_ids), 1);
    tone.estaget0(tf) = tflat.estaget0(loc(tf));
end

% =========================================================================
% LOCAL HELPER: filename without directory (MATLAB's `fileparts` returns
% the leaf via its third output, but `basename` is shorter to type).
% =========================================================================
function b = basename(p)
    [~, name, ext] = fileparts(p);
    b = [name, ext];
end
