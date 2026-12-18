function sila_align_joint_crosstracer()
% SILA_ALIGN_JOINT_CROSSTRACER
%
% Joint alignment of participants scanned with two tracers (R2.4 follow-up,
% for the trajectory plots in crosstracer_trajectory_plots.R).
%
% Every scan of BOTH tracers of a participant is given ONE subid, and the
% combined series is aligned to the existing single-pass pooled curve with
% SILA_estimate(..., 'align_event', 'all'): the scans, with their observed
% spacing in age, are slid along the curve and the shift with the smallest
% sum of squared residuals is kept. One EAOA per participant, so any offset
% between tracers shows up as one tracer's scans lying above the curve and the
% other's below. (Aligning each tracer separately would put both on the curve
% and hide a discontinuity.)
%
% Input : data/crosstracer_sila_input.csv, set == 'tracer_series' (every scan
%         of each tracer, including the OASIS FBP scans acquired within
%         6 months of a PiB scan). All participants with two tracers; the R
%         script selects which to plot.
% Curve : <proc>_final_pooled_single_tsila.csv (same as the main analysis)
% Output: <input_dir>/crosstracer/<proc>_crosstracer_joint_all_scans.csv
%         one row per scan: participant_id, joint_subid, cohort, tracer, age,
%         val, estaget0 (same for all scans of a participant), estdtt0 (time
%         of that scan on the curve) and any other columns SILA_estimate
%         returns (e.g. estval, truncated).
%
% Settings as in the realign scripts: extrap_years = max(adtime),
% truncate_aget0 = 'yes'.

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

input_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models';
xt_dir    = fullfile(input_dir, 'crosstracer');
if ~exist(xt_dir, 'dir'); mkdir(xt_dir); end
data_csv  = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
             'PETonly_clock_paper/data/crosstracer_sila_input.csv'];

proc_methods = { ...
    'TEMPOS-WC',   'wc'   ; ...
    'TEMPOS-COMP', 'wcwm' };

% ---- Load: tracer_series rows, one joint subid per participant ------------
t = readtable(data_csv);
t = t(strcmp(t.set, 'tracer_series'), ...
      {'participant_id','cohort','tracer','proc','pet_age','cl'});
t = renamevars(t, {'pet_age','cl'}, {'age','val'});
[g, upid] = findgroups(t.participant_id);
t.joint_subid = 8000000 + g;                       % numeric id for SILA
fprintf('Loaded %d rows, %d participants (both procs)\n', height(t), numel(upid));

% Every participant must have exactly two tracers
ntr = splitapply(@(x) numel(unique(x)), t.tracer, g);
if any(ntr ~= 2)
    error('%d participant(s) do not have exactly two tracers.', sum(ntr ~= 2));
end

for ip = 1:size(proc_methods, 1)
    proc_name = proc_methods{ip, 1};
    proc_tag  = proc_methods{ip, 2};
    tp = t(strcmp(t.proc, proc_name), :);

    tsila_file = fullfile(input_dir, sprintf('%s_final_pooled_single_tsila.csv', proc_tag));
    if ~exist(tsila_file, 'file')
        fprintf('Skipping %s: no single tsila file at %s\n', proc_tag, tsila_file);
        continue
    end
    st = readtable(tsila_file);

    % Same-day scans with the two tracers give a participant two scans at the
    % same age. SILA's truncation step looks up the estimate at the maximum
    % age and fails if two scans share it, so offset the 2nd, 3rd, ... scan of
    % any exact tie by 0.001 y (~9 h). SILA's 'all' fit works on a 0.01-year
    % grid, so the fit is unchanged; original ages are restored in the output.
    [~, ~, ic] = unique([tp.joint_subid, tp.age], 'rows');
    occ = zeros(height(tp), 1); cnt = zeros(max(ic), 1);
    for r = 1:height(tp)
        cnt(ic(r)) = cnt(ic(r)) + 1;
        occ(r) = cnt(ic(r));
    end
    tp.age_orig = tp.age;
    tp.age      = tp.age + 0.001 * (occ - 1);
    fprintf('  %d scan(s) share an age with another scan of the same participant (%d participants); offset by 0.001 y\n', ...
            sum(occ > 1), numel(unique(tp.joint_subid(occ > 1))));

    fprintf('\n%s: %d scans, %d participants; aligning with align_event = ''all'' ...\n', ...
            proc_tag, height(tp), numel(unique(tp.joint_subid)));
    tout = SILA_estimate(st, tp.age, tp.val, tp.joint_subid, ...
        'align_event',    'all', ...
        'extrap_years',   max(st.adtime), ...
        'truncate_aget0', 'yes');

    % Bring back participant_id, cohort and tracer (SILA returns one row per
    % scan, sorted by subid and age, without the extra columns)
    tout = renamevars(tout, 'subid', 'joint_subid');
    keyt = tp(:, {'joint_subid','age','val','participant_id','cohort','tracer','age_orig'});
    out  = innerjoin(tout, keyt, 'Keys', {'joint_subid','age','val'});
    out.age = out.age_orig;                           % restore original ages
    out.age_orig = [];
    if height(out) ~= height(tp)
        warning(['%s: %d scans in, %d rows after re-joining tracer information ' ...
                 '(duplicate age/value within a participant?). Check before using.'], ...
                proc_tag, height(tp), height(out));
    end

    % One EAOA per participant (expected with align_event = 'all')
    [gg, ~] = findgroups(out.joint_subid);
    nuniq = splitapply(@(x) numel(unique(round(x, 6))), out.estaget0, gg);
    fprintf('  participants with more than one estaget0 value: %d (expected 0)\n', sum(nuniq > 1));

    out = movevars(out, {'participant_id','joint_subid','cohort','tracer'}, 'Before', 1);
    out_file = fullfile(xt_dir, sprintf('%s_crosstracer_joint_all_scans.csv', proc_tag));
    writetable(out, out_file);
    fprintf('  written: %s (%d rows; columns: %s)\n', out_file, height(out), ...
            strjoin(out.Properties.VariableNames, ', '));
end
end
