function sila_holdout_converters_single()
% SILA_HOLDOUT_CONVERTERS_SINGLE
%
% Out-of-sample check of EAOA against observed A- -> A+ conversions
% (reviewer point R1.3), single-pass (non-bootstrap) version.
%
% 1. Loads the same data as sila_final_full_pooled_single.m (TEMPOS-COMP
%    only, drop_flag == 0).
% 2. Identifies observed converters with the SAME rule as the R
%    concordance script (eaoa_observed_conversion_concordance_reverter_
%    sensitivity.R):
%      - scans sorted by age; a "crossing" is a scan >= 20 CL whose
%        previous scan was < 20 CL;
%      - converter   = at least one crossing;
%      - window      = [age of the scan before the first crossing,
%                       age of the first crossing scan];
%      - reverter    = any scan < 20 CL after the first crossing.
%    ALL converters (including reverters) are held out of training, so both
%    the primary sample (non-reverters) and the sensitivity sample (all
%    converters) are out-of-sample.
% 3. Fits the pooled SILA model on everyone EXCEPT the converters, with the
%    smoothing kernel FIXED to the value selected on the full sample (read
%    from wcwm_final_pooled_single_tdrs.csv), so the only change from the
%    published model is the removal of the converters.
% 4. Aligns the held-out converters (all their scans; EAOA from the last
%    scan) to:
%      (a) the hold-out curve  -> out-of-sample EAOA
%      (b) the published full-sample curve -> in-sample EAOA,
%    through the same SILA_estimate call and settings as
%    sila_realign_full_sample_single_final_full_pooled.m
%    (align_event = 'last', truncate_aget0 = 'yes',
%     extrap_years = max(adtime) of the curve used).
% 5. Writes a curve comparison (time from threshold at fixed CL values,
%    full vs hold-out) so you can check whether removing the converters
%    changes the trajectory.
%
% Outputs (in output_dir):
%   wcwm_holdout_converters_list.csv        one row per converter: subid,
%                                           cohort, tracer, n_scans, window,
%                                           reverter flag, last/first ages
%   wcwm_holdout_single_tsila.csv / _tdrs.csv   hold-out model
%   wcwm_holdout_single_converter_onsets.csv    one row per converter:
%                                           estaget0_holdout, estaget0_full
%   wcwm_holdout_single_curve_comparison.csv    adtime at CL grid, full vs
%                                           hold-out, and the difference
%   wcwm_holdout_single_run_info.txt        counts, kernel, settings

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% CONFIGURATION
% =========================================================================
data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/' ...
            'MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv'];

% Published full-sample single-pass model (written by
% sila_final_full_pooled_single.m)
full_dir   = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models';
full_tsila = fullfile(full_dir, 'wcwm_final_pooled_single_tsila.csv');
full_tdrs  = fullfile(full_dir, 'wcwm_final_pooled_single_tdrs.csv');

output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/holdout_converters';
if ~exist(output_dir, 'dir'); mkdir(output_dir); end

proc_name = 'TEMPOS-COMP';
dt        = 0.25;     % as in sila_final_full_pooled_single.m
cp        = 20;       % Centiloid threshold
mxi       = 200;
align     = 'last';
truncate  = 'yes';

% Smoothing kernel:
%   'full'  -> fixed to the kernel selected on the full sample (default)
%   'reopt' -> let SILA re-optimize the kernel on the hold-out training set
sk_mode = 'full';

% CL grid for the curve comparison
cl_grid = (0:5:150)';

% =========================================================================
% LOAD DATA  (matches sila_final_full_pooled_single.m)
% =========================================================================
fprintf('Loading %s\n', data_csv);
t = readtable(data_csv);
t = t(t.drop_flag == 0, :);
t = t(:, {'subid','pet_age','cl','tracer','cohort','proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');
t = t(strcmp(t.proc, proc_name), :);
t = t(~isnan(t.age) & ~isnan(t.val), :);
t = sortrows(t, {'subid','age'});
fprintf('  %s: %d scans, %d participants\n', proc_name, height(t), numel(unique(t.subid)));

% =========================================================================
% IDENTIFY CONVERTERS  (same rule as the R concordance script)
% =========================================================================
[usub, ~, g] = unique(t.subid, 'stable');
nSub = numel(usub);

is_conv   = false(nSub, 1);
is_rev    = false(nSub, 1);
n_scans   = zeros(nSub, 1);
win_lo    = nan(nSub, 1);
win_hi    = nan(nSub, 1);
first_age = nan(nSub, 1);
last_age  = nan(nSub, 1);
cohort    = strings(nSub, 1);
tracer    = strings(nSub, 1);

for i = 1:nSub
    idx = find(g == i);
    a   = t.age(idx);
    v   = t.val(idx);
    pos = v >= cp;
    n_scans(i)   = numel(idx);
    first_age(i) = a(1);
    last_age(i)  = a(end);
    cohort(i)    = string(t.cohort(idx(1)));
    tracer(i)    = string(t.tracer(idx(1)));
    cross = [false; pos(2:end) & ~pos(1:end-1)];
    if any(cross)
        k = find(cross, 1, 'first');
        is_conv(i) = true;
        win_lo(i)  = a(k-1);
        win_hi(i)  = a(k);
        is_rev(i)  = any(~pos(k+1:end));
    end
end

conv_ids = usub(is_conv);
fprintf('  Converters: %d (%d remained A+, %d reverters)\n', ...
        sum(is_conv), sum(is_conv & ~is_rev), sum(is_conv & is_rev));

conv_list = table(usub(is_conv), cohort(is_conv), tracer(is_conv), ...
                  n_scans(is_conv), first_age(is_conv), last_age(is_conv), ...
                  win_lo(is_conv), win_hi(is_conv), is_rev(is_conv), ...
    'VariableNames', {'subid','cohort','tracer','n_scans','first_age', ...
                      'last_age','obs_lo','obs_hi','reverter'});
writetable(conv_list, fullfile(output_dir, 'wcwm_holdout_converters_list.csv'));

% =========================================================================
% TRAINING SET = everyone except the converters
% =========================================================================
is_conv_row = ismember(t.subid, conv_ids);
train = t(~is_conv_row, :);
test  = t( is_conv_row, :);
fprintf('  Training set: %d scans, %d participants (%d with >= 2 scans)\n', ...
        height(train), numel(unique(train.subid)), ...
        sum(groupcounts(train.subid) >= 2));
fprintf('  Held out:     %d scans, %d participants\n', ...
        height(test), numel(unique(test.subid)));

% =========================================================================
% SMOOTHING KERNEL
% =========================================================================
switch sk_mode
    case 'full'
        tdrs_full = readtable(full_tdrs);
        sk = tdrs_full.skern(1);
        fprintf('  Smoothing kernel fixed to full-sample value: sk = %.3f\n', sk);
        % The SILA call below passes the kernel as the 7th positional input.
        % nargin < 0 means SILA uses varargin: check SILA.m by hand in that case.
        n_in = nargin('SILA');
        if n_in >= 0 && n_in < 7
            error(['SILA.m on this path accepts %d inputs, so a fixed kernel ' ...
                   'cannot be passed as the 7th argument. Check how ' ...
                   'SILA_GMM_hybrid_bootstrap_light passes ''sk'' to SILA ' ...
                   'and change the SILA call below to match, or set ' ...
                   'sk_mode = ''reopt''.'], n_in);
        end
    case 'reopt'
        sk = [];
        fprintf('  Smoothing kernel re-optimized on the training set.\n');
    otherwise
        error('Unknown sk_mode: %s', sk_mode);
end

% =========================================================================
% FIT HOLD-OUT MODEL
% =========================================================================
t0 = tic;
if isempty(sk)
    [tsila_ho, tdrs_ho] = SILA(train.age, train.val, train.subid, dt, cp, mxi);
else
    [tsila_ho, tdrs_ho] = SILA(train.age, train.val, train.subid, dt, cp, mxi, sk);
end
fprintf('  Hold-out SILA fit done in %.1f s (kernel used: %.3f)\n', ...
        toc(t0), tdrs_ho.skern(1));
writetable(tsila_ho, fullfile(output_dir, 'wcwm_holdout_single_tsila.csv'));
writetable(tdrs_ho,  fullfile(output_dir, 'wcwm_holdout_single_tdrs.csv'));

% =========================================================================
% ESTIMATE EAOA FOR THE HELD-OUT CONVERTERS
% (same call and settings as sila_realign_full_sample_single_final_full_pooled.m)
% =========================================================================
tsila_full = readtable(full_tsila);

est_ho   = align_to_curve(tsila_ho,   test, conv_ids, align, truncate);
est_full = align_to_curve(tsila_full, test, conv_ids, align, truncate);

onsets = table(conv_ids, est_ho, est_full, est_ho - est_full, ...
    'VariableNames', {'subid','estaget0_holdout','estaget0_full','diff_holdout_minus_full'});
writetable(onsets, fullfile(output_dir, 'wcwm_holdout_single_converter_onsets.csv'));
fprintf('  EAOA estimated for %d / %d converters (hold-out), %d / %d (full)\n', ...
        sum(~isnan(est_ho)), numel(conv_ids), sum(~isnan(est_full)), numel(conv_ids));
fprintf('  Hold-out minus full EAOA: mean %.2f, median %.2f, max |diff| %.2f years\n', ...
        mean(onsets.diff_holdout_minus_full, 'omitnan'), ...
        median(onsets.diff_holdout_minus_full, 'omitnan'), ...
        max(abs(onsets.diff_holdout_minus_full), [], 'omitnan'));

% =========================================================================
% CURVE COMPARISON: time from threshold at fixed CL values
% =========================================================================
t_full = time_at_cl(tsila_full, cl_grid);
t_ho   = time_at_cl(tsila_ho,   cl_grid);
curve_cmp = table(cl_grid, t_full, t_ho, t_ho - t_full, ...
    'VariableNames', {'cl','adtime_full','adtime_holdout','diff_holdout_minus_full'});
writetable(curve_cmp, fullfile(output_dir, 'wcwm_holdout_single_curve_comparison.csv'));

fprintf('\n  Curve comparison (years from 20 CL threshold):\n');
fprintf('    %6s %10s %10s %10s\n', 'CL', 'full', 'holdout', 'diff');
for r = 1:height(curve_cmp)
    if mod(curve_cmp.cl(r), 10) == 0
        fprintf('    %6.0f %10.2f %10.2f %10.2f\n', curve_cmp.cl(r), ...
                curve_cmp.adtime_full(r), curve_cmp.adtime_holdout(r), ...
                curve_cmp.diff_holdout_minus_full(r));
    end
end

% =========================================================================
% RUN INFO
% =========================================================================
fid = fopen(fullfile(output_dir, 'wcwm_holdout_single_run_info.txt'), 'w');
fprintf(fid, 'Run: %s\n', datestr(now));
fprintf(fid, 'Data: %s\nProcessing: %s\n', data_csv, proc_name);
fprintf(fid, 'Scans: %d; participants: %d\n', height(t), nSub);
fprintf(fid, 'Converters held out: %d (%d remained A+, %d reverters); %d scans\n', ...
        sum(is_conv), sum(is_conv & ~is_rev), sum(is_conv & is_rev), height(test));
fprintf(fid, 'Training: %d scans, %d participants\n', height(train), numel(unique(train.subid)));
fprintf(fid, 'sk_mode: %s; kernel used: %.3f\n', sk_mode, tdrs_ho.skern(1));
fprintf(fid, 'dt = %.2f, threshold = %g CL, maxi = %d, align_event = %s, truncate_aget0 = %s\n', ...
        dt, cp, mxi, align, truncate);
fprintf(fid, 'extrap_years = max(adtime): hold-out %.2f, full %.2f\n', ...
        max(tsila_ho.adtime), max(tsila_full.adtime));
fclose(fid);

fprintf('\nOutputs in: %s\n', output_dir);
end


% =========================================================================
% LOCAL: align a set of participants to one curve, one EAOA per participant
% =========================================================================
function est = align_to_curve(tsila, d, ids, align, truncate)
    est = nan(numel(ids), 1);
    try
        tout = SILA_estimate(tsila, d.age, d.val, d.subid, ...
            'align_event',    align, ...
            'extrap_years',   max(tsila.adtime), ...
            'truncate_aget0', truncate);
        [~, ia] = unique(tout.subid, 'last');
        tflat = tout(ia, {'subid','estaget0'});
        [tf, loc] = ismember(ids, tflat.subid);
        est(tf) = tflat.estaget0(loc(tf));
    catch ME
        fprintf(2, '    SILA_estimate failed: %s\n', ME.message);
    end
end

% =========================================================================
% LOCAL: time from threshold (adtime) at given CL values, by linear
% interpolation along the curve. NaN outside the curve's CL range.
% =========================================================================
function out = time_at_cl(tsila, cl)
    [v, ia] = unique(tsila.val, 'stable');   % curve is monotone in val
    a = tsila.adtime(ia);
    [v, o] = sort(v);
    a = a(o);
    out = interp1(v, a, cl, 'linear', NaN);
end
