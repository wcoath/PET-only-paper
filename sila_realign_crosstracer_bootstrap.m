function sila_realign_crosstracer_bootstrap(align)
% Usage:
%   sila_realign_crosstracer_bootstrap()        align_event = 'last', all pseudo-subjects (main run)
%   sila_realign_crosstracer_bootstrap('all')   align_event = 'all', restricted to the 'tracer_series'
%                   pseudo-subjects of participants with >= 2 scans on BOTH
%                   tracers; outputs get a '_crosstracer_all' stem.
%
% align_event = 'all' (SILA_estimate.m): the subject's scans, with their
% observed spacing in age, are slid along the curve and the shift with the
% smallest sum of squared residuals (Centiloid) is kept; estaget0 = age at the
% first scan - fitted time, the same value on every row of that subject.
if nargin < 1 || isempty(align); align = 'last'; end
if ~any(strcmp(align, {'last','all'})); error('align must be ''last'' or ''all''.'); end
% SILA_REALIGN_CROSSTRACER_BOOTSTRAP
%
% Cross-tracer (R1.1 / R2.4) version of
% sila_realign_full_sample_final_full_pooled.m.
%
% Aligns the cross-tracer pseudo-subjects (one subid per participant x
% tracer, written by section 7 of dual_tracer_exploration.R) to every
% replicate of the EXISTING pooled bootstrap tsila curves, exactly as the
% full-sample realign does (align_event = 'last', extrap_years =
% max(adtime) per curve, truncate_aget0 = 'yes'). Each pseudo-subject gets
% B estimates, so each tracer's EAOA has a bootstrapped 95% interval that
% can be compared within participant.
%
% Differences from sila_realign_full_sample_final_full_pooled.m
% ---------------------------------------------------------------------
%   * Input: crosstracer_sila_input.csv (not the full analysis CSV).
%   * NO drop_flag filter: the alternate-tracer (drop_flag == 1) and
%     short-interval FBP scans are exactly the scans this run needs.
%   * Outputs go to <output_dir>/crosstracer/ with a '_crosstracer' stem,
%     so the main realign outputs are not overwritten.
%   * Checks that every subid has a single tracer.
%
% No SILA models are refitted; the curves are the same pooled curves used
% for the main analysis.
%
% Inputs
%   <output_dir>/<proc>_final_pooled_bootstrap_boot_tsila.csv
%   .../data/crosstracer_sila_input.csv
%       Columns used: subid (pseudo-subid), pet_age, cl, tracer, cohort, proc.
%       Other columns (set, participant_id, orig_subid, source, drop_flag)
%       are carried in the key file for analysis in R.
%
% Outputs (in <output_dir>/crosstracer/)
%   <proc>_crosstracer_boot_onsets.csv   orig_subid, estaget0, bootstrap
%   <proc>_crosstracer_ci_table.csv      orig_subid, n_obs, mean, median,
%                                        lower, upper, ci_length, n_rep
%   (orig_subid here is the PSEUDO-subid; join to crosstracer_sila_key.csv
%    on subid to get participant_id, tracer and set.)

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')
silaPath = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main';

% =========================================================================
% CONFIGURATION
% =========================================================================
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_bootstrap';
xt_dir     = fullfile(output_dir, 'crosstracer');
if ~exist(xt_dir, 'dir'); mkdir(xt_dir); end

data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/crosstracer_sila_input.csv'];

truncate = 'yes';
nWorkers = 2;   % one worker per processing method

proc_methods = { ...
    'TEMPOS-WC',   'wc'   ; ...
    'TEMPOS-COMP', 'wcwm' };

% =========================================================================
% LOAD DATA  (no drop_flag filter - see header)
% =========================================================================
fprintf('Loading cross-tracer input: %s\n', data_csv);
t = readtable(data_csv);
if strcmp(align, 'all')
    t = keep_longitudinal_both(t);
end
t = t(:, {'subid','pet_age','cl','tracer','cohort','proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');
fprintf('  %d rows, %d pseudo-subjects (across all procs)\n', ...
        height(t), numel(unique(t.subid)));

% Each pseudo-subject must have exactly one tracer
[us, ~, iu] = unique(t.subid);
nTr = accumarray(iu, (1:height(t))', [], @(r) numel(unique(t.tracer(r))));
if any(nTr ~= 1)
    error('%d subid(s) have more than one tracer; check the export.', sum(nTr ~= 1));
end
fprintf('  check passed: one tracer per subid (%d subids)\n', numel(us));

% =========================================================================
% BUILD JOB LIST
% =========================================================================
jobs = struct('label', {}, 'out_stem', {}, ...
              'age', {}, 'val', {}, 'subid', {}, 'tsila_file', {});

for ip = 1:size(proc_methods, 1)
    proc_name = proc_methods{ip, 1};
    proc_tag  = proc_methods{ip, 2};
    tp = t(strcmp(t.proc, proc_name), :);

    if isempty(tp)
        fprintf('Skipping %s: no rows with proc == "%s".\n', proc_tag, proc_name);
        continue
    end

    % Curves: the SAME pooled bootstrap curves as the main analysis
    tsila_file = fullfile(output_dir, sprintf('%s_final_pooled_bootstrap_boot_tsila.csv', proc_tag));
    if ~exist(tsila_file, 'file')
        fprintf('Skipping %s: no boot_tsila file at %s\n', proc_tag, tsila_file);
        continue
    end

    jb = struct();
    jb.label      = proc_tag;
    jb.out_stem   = sprintf('%s_crosstracer%s', proc_tag, suffix_for(align));
    jb.age        = tp.age;
    jb.val        = tp.val;
    jb.subid      = tp.subid;
    jb.tsila_file = tsila_file;
    jobs(end+1) = jb; %#ok<AGROW>

    fprintf('Queued %s : %d rows, %d pseudo-subjects, tsila = %s\n', ...
            jb.label, height(tp), numel(unique(tp.subid)), basename(tsila_file));
end

nJobs = numel(jobs);
if nJobs == 0
    error('No jobs queued. Check inputs.');
end

% =========================================================================
% PARALLEL EXECUTION
% =========================================================================
fprintf('\nLaunching %d realignment jobs on up to %d workers ...\n', nJobs, nWorkers);
pool = gcp('nocreate');
if isempty(pool); pool = parpool(min(nWorkers, nJobs)); end %#ok<NASGU>

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir); scriptDir = pwd; end

futures(1:nJobs) = parallel.FevalFuture;
for k = 1:nJobs
    futures(k) = parfeval(@runOneRealign, 2, jobs(k), ...
                          align, truncate, scriptDir, silaPath);
end

% =========================================================================
% HARVEST OUTPUTS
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
            stem = jobs(k).out_stem;
            writetable(boot_onsets, fullfile(xt_dir, [stem '_boot_onsets.csv']));
            writetable(ci_table,    fullfile(xt_dir, [stem '_ci_table.csv']));
            status{k} = 'SUCCESS';
            fprintf('  [DONE %d/%d] %s : %d pseudo-subjects x %d reps written\n', ...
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
        fprintf('  [FAIL %d/%d] %s : %s\n', nDone, nJobs, jobs(k).label, errMsg{k});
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
fprintf('\nOutputs in: %s\n', xt_dir);

end % ===================== MAIN FUNCTION END =============================


% =========================================================================
% LOCAL FUNCTION: one processing-method realignment job (unchanged from the
% full-sample realign apart from log wording)
% =========================================================================
function [boot_onsets, ci_table] = runOneRealign(job, align, truncate, ...
                                                  scriptDir, silaPath)

    addpath(scriptDir);
    addpath(silaPath);

    fprintf('>>> START %s (aligning %d pseudo-subjects to existing pooled curves)\n', ...
            job.label, numel(unique(job.subid)));

    bt   = readtable(job.tsila_file);
    reps = unique(bt.bootstrap);
    reps = reps(reps ~= 0);
    nRep = numel(reps);
    fprintf('    %d replicate curve(s) in boot_tsila\n', nRep);

    [ukeys, ~, kidx] = unique(bt.bootstrap);
    bt_group = containers.Map('KeyType', 'double', 'ValueType', 'any');
    for g = 1:numel(ukeys)
        bt_group(ukeys(g)) = bt(kidx == g, :);
    end

    [usub, ~, ~] = unique(job.subid, 'stable');
    nSub = numel(usub);

    n_obs = zeros(nSub, 1);
    for q = 1:nSub
        n_obs(q) = sum(job.subid == usub(q));
    end

    estaget0_mat = nan(nSub, nRep);

    t_start = tic;
    for r = 1:nRep
        b       = reps(r);
        tsila_b = bt_group(b);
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

    fprintf('    packing outputs (%d pseudo-subjects x %d reps = %d rows)\n', ...
            nSub, nRep, nSub * nRep);
    orig_subid_col = repmat(usub,     nRep, 1);
    estaget0_col   = reshape(estaget0_mat, [], 1);
    bootstrap_col  = repelem(reps(:), nSub);
    boot_onsets = table(orig_subid_col, estaget0_col, bootstrap_col, ...
                        'VariableNames', {'orig_subid','estaget0','bootstrap'});

    fprintf('    building per-pseudo-subject CI summary\n');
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
% LOCAL HELPERS (unchanged)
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

function b = basename(p)
    [~, name, ext] = fileparts(p);
    b = [name, ext];
end

function sfx = suffix_for(align)
    if strcmp(align, 'all'); sfx = '_all'; else; sfx = ''; end
end

function t = keep_longitudinal_both(t)
% 'tracer_series' pseudo-subjects (all scans of one tracer) for participants
% with >= 2 scans on BOTH of their tracers. Scans are counted on the
% TEMPOS-COMP rows so the two processing methods are not double counted.
    t  = t(strcmp(t.set, 'tracer_series'), :);
    tc = t(strcmp(t.proc, 'TEMPOS-COMP'), :);
    [g, sid] = findgroups(tc.subid);
    nscan = splitapply(@numel, tc.pet_age, g);
    pid   = splitapply(@(x) x(1), tc.participant_id, g);
    islong = nscan >= 2;
    [gp, upid] = findgroups(pid(islong));
    nlong    = splitapply(@numel, sid(islong), gp);
    keep_pid = upid(nlong == 2);
    keep_sub = sid(islong & ismember(pid, keep_pid));
    t = t(ismember(t.subid, keep_sub), :);
    fprintf('  align = ''all'': %d participants with >= 2 scans on both tracers, %d pseudo-subjects, %d rows (both procs)\n', ...
            numel(keep_pid), numel(keep_sub), height(t));
end
