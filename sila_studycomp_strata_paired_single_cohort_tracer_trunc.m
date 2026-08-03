function sila_studycomp_strata_paired_single_cohort_tracer_trunc()
% SILA_STUDYCOMP_STRATA_PAIRED_SINGLE  Point-estimate counterpart to
%                                       sila_studycomp_strata_paired_bootstrap
%
% Runs ONE SILA fit per (processing method x strata level) on the actual,
% non-resampled data to produce the point estimate of pooled-vs-stratified
% onset differences. Same job grid, same data loader, same missing-token
% handling, same kernel pre-optimisation as the bootstrap wrapper, so the
% outputs are directly comparable.
%
% This is the single-run companion to sila_studycomp_strata_paired_bootstrap.
% Use it to get the actual model values (estaget0_pooled, estaget0_strat,
% diff) on the real data without resampling noise; the bootstrap variant
% then tells you how stable those numbers are.
%
% Output naming uses the same stem as the bootstrap wrapper, with
% "_single" replacing "_paired" so the two sets of outputs sit alongside
% each other and don't overwrite anything:
%   {proc}_{strata}_studycomp_fulldata_single_onsets.csv      (per subject)
%   {proc}_{strata}_studycomp_fulldata_single_diff_summary.csv (per stratum)
%   {proc}_{strata}_studycomp_fulldata_single_tsila.csv       (curves)
%   {proc}_{strata}_studycomp_fulldata_single_tdrs.csv        (rate tables)

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% LOAD DATA  (once)
% =========================================================================
t = readtable(['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
    'PETonly_clock_paper/data/' ...
    'MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv']);

%drop rows to include only single tracer trajectories 
%drop_flag is set to 1 to remove a row, keeping overall rarest tracer if multiple tracers have
%longitudinal trajectories
t = t(t.drop_flag == 0, :);
t = t(:, {'subid','pet_age','cl','tracer','cohort','proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');

% =========================================================================
% CONFIGURATION  (matches the bootstrap wrapper for direct comparability)
% =========================================================================
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/stratified_paired_bootstrap_cohort_tracer_trunc';
if ~exist(output_dir, 'dir'); mkdir(output_dir); end

dt  = 0.25;     % Euler step (years)
cp  = 20;       % fixed Centiloid threshold (use_gmm = false in bootstrap)
mxi = 200;      % max integration iterations
sk_fixed = 0.2; % FIXED LOESS kernel shared by all pooled + stratified fits
                % across every proc x strata job (avg of the three per-proc
                % auto-optimised kernels) so pooled-vs-strat diffs are
                % comparable across processing methods
align = 'last'; %   'align_event'   - SILA_estimate alignment: 'first','last','all' (def 'last')
extrap = 10; %extrap years for linear model, boosted from default of 3
truncate = 'yes';
% Whether to write the per-fit SILA curves (tsila + tdrs). Set false if
% you only need the per-subject diff table and want to skip the
% per-stratum curve CSVs.
save_curves = true;

% Processing methods (must match the bootstrap wrapper)
proc_methods = { ...
    'TEMPOS-WC',       'wc'    ; ...
    'TEMPOS-COMP',     'wcwm'  ; ...
    'Study-specific',  'study' };

% Stratifying variables (must match the bootstrap wrapper)
strata_vars = { ...
    'cohort',       'cohort' ; ...
    'tracer',       'tracer' };

% Sentinel values treated as missing strata (must match the bootstrap wrapper)
missing_tokens = {'NA','N/A','#N/A','NaN','NULL','NONE','.', ...
                  'UNKNOWN','MISSING','UNK','-','--'};

% =========================================================================
% BUILD JOB LIST
% Identical filtering logic to sila_studycomp_strata_paired_bootstrap so
% the single-pass output and the bootstrap output cover the SAME subjects.
% Any change here should be mirrored in the bootstrap wrapper and vice
% versa.
% =========================================================================
jobs = struct('label', {}, 'stem', {}, 'age', {}, 'val', {}, ...
               'subid', {}, 'strata', {}, 'sk', {});

for ip = 1:size(proc_methods, 1)
    proc_name = proc_methods{ip, 1};
    proc_tag  = proc_methods{ip, 2};
    tp = t(strcmp(t.proc, proc_name), :);

    for is = 1:size(strata_vars, 1)
        strata_col = strata_vars{is, 1};
        strata_tag = strata_vars{is, 2};

        n_rows_proc = height(tp);

        % --- Step 1: row-level missing/blank/sentinel mask ---------------
        strat_raw = tp.(strata_col);
        if isnumeric(strat_raw) || islogical(strat_raw)
            keep_row = ~isnan(double(strat_raw));
            strat_str = string(strat_raw);
        else
            strat_str = string(strat_raw);
            keep_row  = ~ismissing(strat_str) ...
                      & strlength(strip(strat_str)) > 0 ...
                      & ~ismember(upper(strip(strat_str)), upper(missing_tokens));
        end
        tps = tp(keep_row, :);
        n_dropped_rows = n_rows_proc - height(tps);

        if isempty(tps)
            fprintf('Skipping %s|%s: no rows with a valid %s value.\n', ...
                proc_tag, strata_tag, strata_col);
            continue
        end

        % --- Step 2: enforce ONE well-defined label per subject ----------
        subj_ids   = unique(tps.subid);
        bad_subj   = false(numel(subj_ids), 1);
        for q = 1:numel(subj_ids)
            lv = unique(string(tps.(strata_col)(tps.subid == subj_ids(q))));
            if numel(lv) ~= 1
                bad_subj(q) = true;
            end
        end
        n_conflict_subj = sum(bad_subj);
        if n_conflict_subj > 0
            drop_ids = subj_ids(bad_subj);
            tps = tps(~ismember(tps.subid, drop_ids), :);
        end

        all_subj_in_proc = unique(tp.subid);
        kept_subj        = unique(tps.subid);
        n_subj_no_strata = numel(setdiff(all_subj_in_proc, kept_subj)) ...
                           - n_conflict_subj;
        n_subj_no_strata = max(n_subj_no_strata, 0);

        if isempty(tps)
            fprintf(['Skipping %s|%s: every subject dropped ', ...
                     '(no consistent %s label).\n'], ...
                proc_tag, strata_tag, strata_col);
            continue
        end

        fprintf(['  %s|%s: kept %d subj / %d obs | dropped %d obs ', ...
                 '(missing label), %d subj (no label), %d subj ', ...
                 '(conflicting labels)\n'], ...
            proc_tag, strata_tag, numel(unique(tps.subid)), height(tps), ...
            n_dropped_rows, n_subj_no_strata, n_conflict_subj);

        j = struct();
        j.label  = sprintf('%s | %s', proc_tag, strata_tag);
        j.stem   = sprintf('%s_%s_studycomp_fulldata_single', proc_tag, strata_tag);
        j.age    = tps.age;
        j.val    = tps.val;
        j.subid  = tps.subid;
        j.strata = tps.(strata_col);
        j.sk     = [];   % populated below
        jobs(end+1) = j; %#ok<AGROW>
    end
end

nJobs = numel(jobs);
if nJobs == 0
    error('No runnable jobs were built; check data and strata columns.');
end

% =========================================================================
% PRE-OPTIMIZE THE SMOOTHING KERNEL  (once per job)
%
% For consistency with the bootstrap wrapper we run the same one-time
% kernel optimisation on the pooled data for each job and reuse that
% kernel for both the pooled fit and the stratified fits. Two reasons:
%   1. It keeps the single-run point estimate on the same kernel scale as
%      the bootstrap (which uses this pre-optimised kernel for every
%      replicate).
%   2. Holding the kernel constant across pooled vs stratified isolates
%      model-SHAPE changes from kernel-SIZE changes - the same reasoning
%      that drives the bootstrap's choice.
% =========================================================================
% fprintf('\nPre-optimizing SILA smoothing kernel for each job...\n');
% t_preopt = tic;
% for k = 1:nJobs
%     t_job = tic;
%     try
%         [~, tdrs_pre] = SILA(jobs(k).age, jobs(k).val, jobs(k).subid, ...
%                              dt, cp, mxi);
%         jobs(k).sk = tdrs_pre.skern(1);
%         fprintf('  [%2d/%d] %s  sk = %.3f  (%.1f s)\n', ...
%             k, nJobs, jobs(k).label, jobs(k).sk, toc(t_job));
%     catch ME
%         fprintf(2, '  [%2d/%d] %s  PRE-OPT FAILED: %s\n', ...
%             k, nJobs, jobs(k).label, ME.message);
%         fprintf(2, '         falling back to per-fit kernel optimisation for this job.\n');
%         jobs(k).sk = [];
%     end
% end
% fprintf('Kernel pre-optimization done in %.1f s.\n\n', toc(t_preopt));

% =========================================================================
% RUN JOBS SEQUENTIALLY
% A single SILA fit per stratum takes seconds, so we don't bother with
% a parallel pool here. Each job's pooled and stratified curves +
% per-subject diff table are written immediately after the job runs;
% if you Ctrl-C mid-way through, completed jobs are already on disk.
% =========================================================================
fprintf('Running %d proc x strata jobs sequentially...\n', nJobs);
tStart = tic;

status   = repmat({'PENDING'}, 1, nJobs);
errMsg   = repmat({''},        1, nJobs);

for k = 1:nJobs
    fprintf('\n----- [%d/%d] %s -----\n', k, nJobs, jobs(k).label);
    try
        [onsets, diff_summary, tsila_curves, tdrs_curves, ~] = ...
            SILA_strata_single_pass( ...
                jobs(k).age, jobs(k).val, jobs(k).subid, jobs(k).strata, ...
                dt, cp, mxi, ...
                'sk',                   sk_fixed, ...
                'min_stratum_subjects', 8, ...
                'align_event',       align, ...
                'truncate_aget0',       truncate, ...
                'extrap_years',       extrap, ...
                'verbose',              true);

        stem = jobs(k).stem;
        writetable(onsets, ...
            fullfile(output_dir, [stem '_onsets.csv']));
        writetable(diff_summary, ...
            fullfile(output_dir, [stem '_diff_summary.csv']));
        if save_curves && ~isempty(tsila_curves)
            writetable(tsila_curves, ...
                fullfile(output_dir, [stem '_tsila.csv']));
        end
        if save_curves && ~isempty(tdrs_curves)
            writetable(tdrs_curves, ...
                fullfile(output_dir, [stem '_tdrs.csv']));
        end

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
            fprintf('  [%s] %s\n', jobs(k).label, errMsg{k});
        end
    end
end

fprintf('\nOutputs in: %s\n', output_dir);

end
