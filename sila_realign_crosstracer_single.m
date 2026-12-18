function sila_realign_crosstracer_single(align)
% Usage:
%   sila_realign_crosstracer_single()        align_event = 'last', all pseudo-subjects (main run)
%   sila_realign_crosstracer_single('all')   align_event = 'all', restricted to the 'tracer_series'
%                   pseudo-subjects of participants with >= 2 scans on BOTH
%                   tracers; outputs get a '_crosstracer_all' stem.
%
% align_event = 'all' (SILA_estimate.m): the subject's scans, with their
% observed spacing in age, are slid along the curve and the shift with the
% smallest sum of squared residuals (Centiloid) is kept; estaget0 = age at the
% first scan - fitted time, the same value on every row of that subject.
if nargin < 1 || isempty(align); align = 'last'; end
if ~any(strcmp(align, {'last','all'})); error('align must be ''last'' or ''all''.'); end
% SILA_REALIGN_CROSSTRACER_SINGLE
%
% Point-estimate companion to sila_realign_crosstracer_bootstrap.m, and the
% cross-tracer (R1.1 / R2.4) version of
% sila_realign_full_sample_single_final_full_pooled.m.
%
% Aligns the cross-tracer pseudo-subjects (one subid per participant x
% tracer, from section 7 of dual_tracer_exploration.R) to the EXISTING
% single-pass pooled tsila curve, with the same alignment settings as the
% main analysis (align_event = 'last', extrap_years = max(adtime),
% truncate_aget0 = 'yes').
%
% Differences from sila_realign_full_sample_single_final_full_pooled.m
%   * Input: crosstracer_sila_input.csv; NO drop_flag filter.
%   * Outputs in <input_dir>/crosstracer/ with a '_crosstracer' stem.
%   * Checks that every subid has a single tracer.
%
% Output (in <input_dir>/crosstracer/)
%   <proc>_crosstracer_onsets_realigned.csv
%       One row per pseudo-subject: orig_subid (= pseudo-subid), n_obs,
%       estaget0. Join to crosstracer_sila_key.csv on subid.

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% CONFIGURATION
% =========================================================================
input_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models';
xt_dir    = fullfile(input_dir, 'crosstracer');
if ~exist(xt_dir, 'dir'); mkdir(xt_dir); end

data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/crosstracer_sila_input.csv'];

truncate = 'yes';

proc_methods = { ...
    'TEMPOS-WC',   'wc'   ; ...
    'TEMPOS-COMP', 'wcwm' };

% =========================================================================
% LOAD DATA  (no drop_flag filter)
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

    % Curve: the SAME single-pass pooled curve as the main analysis
    tsila_file = fullfile(input_dir, sprintf('%s_final_pooled_single_tsila.csv', proc_tag));
    if ~exist(tsila_file, 'file')
        fprintf('Skipping %s: no single tsila file at %s\n', proc_tag, tsila_file);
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
% RUN JOBS SEQUENTIALLY
% =========================================================================
fprintf('\nRunning %d realign-single jobs sequentially ...\n', nJobs);
status = repmat({'PENDING'}, 1, nJobs);
errMsg = repmat({''},        1, nJobs);
tStart = tic;

for k = 1:nJobs
    fprintf('\n----- [%d/%d] %s -----\n', k, nJobs, jobs(k).label);
    try
        onsets = runOneRealignSingle(jobs(k), align, truncate);
        writetable(onsets, fullfile(xt_dir, [jobs(k).out_stem '_onsets_realigned.csv']));

        status{k} = 'SUCCESS';
        fprintf('  [DONE %d/%d] %s : %d pseudo-subjects, %d with an estimate\n', ...
                k, nJobs, jobs(k).label, height(onsets), sum(~isnan(onsets.estaget0)));
    catch ME
        status{k} = 'FAILED';
        errMsg{k} = ME.message;
        fprintf(2, '  [FAIL %d/%d] %s\n    %s\n', k, nJobs, jobs(k).label, ME.message);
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
% LOCAL FUNCTION: one processing-method job, single-pass curve (unchanged)
% =========================================================================
function onsets = runOneRealignSingle(job, align, truncate)

    fprintf('>>> START %s (aligning %d pseudo-subjects to single-pass curve)\n', ...
            job.label, numel(unique(job.subid)));

    st = readtable(job.tsila_file);

    [usub, ~, ~] = unique(job.subid, 'stable');
    nSub = numel(usub);
    n_obs = zeros(nSub, 1);
    for q = 1:nSub
        n_obs(q) = sum(job.subid == usub(q));
    end

    estaget0 = nan(nSub, 1);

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
