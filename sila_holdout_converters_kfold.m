function sila_holdout_converters_kfold()
% SILA_HOLDOUT_CONVERTERS_KFOLD
%
% Out-of-sample check of EAOA against observed A- -> A+ conversions
% (reviewer point R1.3) by 10-fold cross-validation.
%
% Why folds rather than holding out all converters at once: converters are
% selected on the outcome (their CL rose through 20 CL), so removing all of
% them leaves a training set depleted of fast accumulation near the
% threshold and biases the trajectory there (single hold-out run, 17 Dec:
% 20 -> 30 CL took 2.8 instead of 2.1 years). Here ALL participants are
% split into folds, so each training set keeps ~90% of the converters and
% the same composition as the full sample.
%
% Steps
%   1. Load TEMPOS-COMP data as in sila_final_full_pooled_single.m.
%   2. Identify converters with the same rule as the R concordance script
%      (first crossing of 20 CL; reverter = any scan < 20 CL afterwards).
%   3. Assign ALL participants to K folds, stratified by cohort x converter
%      status (seeded).
%   4. For each fold k: fit pooled SILA on the other K-1 folds (kernel fixed
%      to the full-sample value), estimate EAOA for fold k's converters from
%      their last scan; optionally run a B-replicate bootstrap on the same
%      training set and align fold k's converters to every replicate curve.
%   5. Also align all converters to the published full-sample curve
%      (in-sample comparison, same SILA_estimate call).
%
% Output file names match sila_holdout_converters_single.m /
% _bootstrap.m, so eaoa_holdout_converters_summary.R can read this folder
% (set design <- "kfold" there).
%
% Outputs (in output_dir):
%   wcwm_holdout_fold_assignment.csv            subid, cohort, converter, fold
%   wcwm_holdout_converters_list.csv            converters + fold
%   wcwm_holdout_single_converter_onsets.csv    estaget0_holdout (own fold's
%                                               model), estaget0_full, diff, fold
%   wcwm_kfold_fold_tsila.csv                   the K single-pass fold curves
%   wcwm_kfold_curve_comparison.csv             adtime at CL grid by fold vs full
%   wcwm_holdout_bootstrap_converter_ci_table.csv   (if run_bootstrap)
%   wcwm_kfold_run_info.txt

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')
silaPath = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main';

% =========================================================================
% CONFIGURATION
% =========================================================================
data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/' ...
            'MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv'];
full_dir   = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models';
full_tsila = fullfile(full_dir, 'wcwm_final_pooled_single_tsila.csv');
full_tdrs  = fullfile(full_dir, 'wcwm_final_pooled_single_tdrs.csv');

output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/holdout_converters_kfold';
if ~exist(output_dir, 'dir'); mkdir(output_dir); end

proc_name = 'TEMPOS-COMP';
K         = 10;       % folds
dt        = 0.25;
cp        = 20;
mxi       = 200;
align     = 'last';
truncate  = 'yes';
cl_grid   = (0:5:150)';

run_bootstrap = true;  % bootstrap per fold (needed for interval overlap)
B             = 200;   % bootstrap replicates per fold
master_seed   = 20261217;

% Folds run in parallel with parfeval (one fold per worker). Set to 0 to
% run serially in the client (easier to debug).
nWorkers = 5;

% =========================================================================
% LOAD DATA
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
% CONVERTERS  (same rule as sila_holdout_converters_single.m)
% =========================================================================
[usub, ~, g] = unique(t.subid, 'stable');
nSub = numel(usub);
is_conv = false(nSub,1); is_rev = false(nSub,1); n_scans = zeros(nSub,1);
win_lo = nan(nSub,1); win_hi = nan(nSub,1);
first_age = nan(nSub,1); last_age = nan(nSub,1);
cohort = strings(nSub,1); tracer = strings(nSub,1);

for i = 1:nSub
    idx = find(g == i);
    a = t.age(idx); v = t.val(idx); pos = v >= cp;
    n_scans(i) = numel(idx); first_age(i) = a(1); last_age(i) = a(end);
    cohort(i) = string(t.cohort(idx(1))); tracer(i) = string(t.tracer(idx(1)));
    cross = [false; pos(2:end) & ~pos(1:end-1)];
    if any(cross)
        k = find(cross, 1, 'first');
        is_conv(i) = true; win_lo(i) = a(k-1); win_hi(i) = a(k);
        is_rev(i) = any(~pos(k+1:end));
    end
end
fprintf('  Converters: %d (%d remained A+, %d reverters)\n', ...
        sum(is_conv), sum(is_conv & ~is_rev), sum(is_conv & is_rev));

% =========================================================================
% FOLD ASSIGNMENT: all participants, stratified by cohort x converter
% =========================================================================
rng(master_seed, 'twister');
fold = zeros(nSub, 1);
strata = cohort + "_" + string(is_conv);
ustr = unique(strata);
offset = 0;
for s = 1:numel(ustr)
    members = find(strata == ustr(s));
    members = members(randperm(numel(members)));
    % continue the round-robin across strata so fold sizes stay balanced
    fold(members) = mod(offset + (0:numel(members)-1)', K) + 1;
    offset = offset + numel(members);
end

fold_tab = table(usub, cohort, is_conv, is_rev, fold, ...
    'VariableNames', {'subid','cohort','converter','reverter','fold'});
writetable(fold_tab, fullfile(output_dir, 'wcwm_holdout_fold_assignment.csv'));

fprintf('  Fold sizes (participants / converters):\n');
for k = 1:K
    fprintf('    fold %2d: %4d / %3d\n', k, sum(fold == k), sum(fold == k & is_conv));
end

conv_ids  = usub(is_conv);
conv_fold = fold(is_conv);
conv_list = table(conv_ids, cohort(is_conv), tracer(is_conv), n_scans(is_conv), ...
                  first_age(is_conv), last_age(is_conv), win_lo(is_conv), ...
                  win_hi(is_conv), is_rev(is_conv), conv_fold, ...
    'VariableNames', {'subid','cohort','tracer','n_scans','first_age','last_age', ...
                      'obs_lo','obs_hi','reverter','fold'});
writetable(conv_list, fullfile(output_dir, 'wcwm_holdout_converters_list.csv'));

% Map each scan to its participant's fold
row_fold = fold(g);

% =========================================================================
% KERNEL (fixed to the full-sample value)
% =========================================================================
tdrs_full = readtable(full_tdrs);
sk = tdrs_full.skern(1);
fprintf('  Smoothing kernel fixed to full-sample value: sk = %.3f\n', sk);
n_in = nargin('SILA');
if n_in >= 0 && n_in < 7
    error(['SILA.m accepts %d inputs, so the fixed kernel cannot be passed as ' ...
           'the 7th argument. Adjust the SILA call in runOneFold.'], n_in);
end

% =========================================================================
% BUILD FOLD JOBS  (each carries its own pre-sliced data)
% =========================================================================
jobs = struct('k', {}, 'train_age', {}, 'train_val', {}, 'train_subid', {}, ...
              'test_age', {}, 'test_val', {}, 'test_subid', {}, ...
              'test_ids', {}, 'seed', {});
for k = 1:K
    is_train = row_fold ~= k;
    is_test  = row_fold == k & ismember(t.subid, conv_ids);
    jb.k           = k;
    jb.train_age   = t.age(is_train);
    jb.train_val   = t.val(is_train);
    jb.train_subid = t.subid(is_train);
    jb.test_age    = t.age(is_test);
    jb.test_val    = t.val(is_test);
    jb.test_subid  = t.subid(is_test);
    jb.test_ids    = conv_ids(conv_fold == k);
    jb.seed        = master_seed + k;
    jobs(end+1) = jb; %#ok<AGROW>
end

% =========================================================================
% RUN FOLDS
% =========================================================================
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir); scriptDir = pwd; end
res = cell(K, 1);
tStart = tic;

if nWorkers > 1
    pool = gcp('nocreate');
    if isempty(pool) || pool.NumWorkers ~= nWorkers
        if ~isempty(pool); delete(pool); end
        pool = parpool('local', nWorkers);
    end
    futures(1:K) = parallel.FevalFuture;
    for k = 1:K
        futures(k) = parfeval(pool, @runOneFold, 1, jobs(k), dt, cp, mxi, sk, ...
                              align, truncate, cl_grid, run_bootstrap, B, ...
                              scriptDir, silaPath);
    end
    for n = 1:K
        [k, out] = fetchNext(futures);
        res{k} = out;
        d = futures(k).Diary;
        if ~isempty(strtrim(d)); fprintf('%s', d); end
        fprintf('  [fold %d done, %d/%d, %.1f min]\n', k, n, K, toc(tStart)/60);
    end
else
    for k = 1:K
        res{k} = runOneFold(jobs(k), dt, cp, mxi, sk, align, truncate, ...
                            cl_grid, run_bootstrap, B, scriptDir, silaPath);
        fprintf('  [fold %d done, %.1f min]\n', k, toc(tStart)/60);
    end
end

% =========================================================================
% IN-SAMPLE ESTIMATES FROM THE PUBLISHED FULL-SAMPLE CURVE
% =========================================================================
tsila_full = readtable(full_tsila);
is_conv_row = ismember(t.subid, conv_ids);
est_full = align_to_curve(tsila_full, t.age(is_conv_row), t.val(is_conv_row), ...
                          t.subid(is_conv_row), conv_ids, align, truncate);
t_full = time_at_cl(tsila_full, cl_grid);

% =========================================================================
% COLLECT AND WRITE
% =========================================================================
est_ho = nan(numel(conv_ids), 1);
ci_lo = nan(numel(conv_ids), 1); ci_hi = ci_lo; ci_med = ci_lo; ci_mean = ci_lo; ci_n = zeros(numel(conv_ids), 1);
fold_tsila = table();
curve_cmp  = table();
for k = 1:K
    r = res{k};
    [tf, loc] = ismember(r.ids, conv_ids);
    est_ho(loc(tf)) = r.est(tf);
    if run_bootstrap
        ci_lo(loc(tf))   = r.ci_lo(tf);
        ci_hi(loc(tf))   = r.ci_hi(tf);
        ci_med(loc(tf))  = r.ci_med(tf);
        ci_mean(loc(tf)) = r.ci_mean(tf);
        ci_n(loc(tf))    = r.ci_n(tf);
    end
    ts = r.tsila(:, {'val','adtime'});
    ts.fold = repmat(k, height(ts), 1);
    fold_tsila = [fold_tsila; ts]; %#ok<AGROW>
    curve_cmp = [curve_cmp; table(repmat(k, numel(cl_grid), 1), cl_grid, t_full, ...
                 r.t_grid, r.t_grid - t_full, ...
                 'VariableNames', {'fold','cl','adtime_full','adtime_holdout', ...
                                   'diff_holdout_minus_full'})]; %#ok<AGROW>
end

onsets = table(conv_ids, est_ho, est_full, est_ho - est_full, conv_fold, ...
    'VariableNames', {'subid','estaget0_holdout','estaget0_full', ...
                      'diff_holdout_minus_full','fold'});
writetable(onsets,     fullfile(output_dir, 'wcwm_holdout_single_converter_onsets.csv'));
writetable(fold_tsila, fullfile(output_dir, 'wcwm_kfold_fold_tsila.csv'));
writetable(curve_cmp,  fullfile(output_dir, 'wcwm_kfold_curve_comparison.csv'));
if run_bootstrap
    ci_table = table(conv_ids, ci_mean, ci_med, ci_lo, ci_hi, ci_hi - ci_lo, ci_n, conv_fold, ...
        'VariableNames', {'subid','mean','median','lower','upper','ci_length','n_rep','fold'});
    writetable(ci_table, fullfile(output_dir, 'wcwm_holdout_bootstrap_converter_ci_table.csv'));
end

% =========================================================================
% CONSOLE SUMMARY
% =========================================================================
fprintf('\nEAOA estimated for %d / %d converters (cross-validated), %d / %d (full)\n', ...
        sum(~isnan(est_ho)), numel(conv_ids), sum(~isnan(est_full)), numel(conv_ids));
dd = onsets.diff_holdout_minus_full;
fprintf('Cross-validated minus full EAOA: mean %.2f, median %.2f, max |diff| %.2f years\n', ...
        mean(dd, 'omitnan'), median(dd, 'omitnan'), max(abs(dd), [], 'omitnan'));

fprintf('\nFold curves vs full curve, time from threshold (years):\n');
fprintf('  %5s %8s %22s %10s\n', 'CL', 'full', 'folds min - max', 'max|diff|');
for c = [10 20 30 40 50 60 70 80 90 100 120 150]
    rr = curve_cmp(curve_cmp.cl == c, :);
    fprintf('  %5d %8.2f %10.2f - %8.2f %10.2f\n', c, rr.adtime_full(1), ...
            min(rr.adtime_holdout), max(rr.adtime_holdout), ...
            max(abs(rr.diff_holdout_minus_full)));
end

fid = fopen(fullfile(output_dir, 'wcwm_kfold_run_info.txt'), 'w');
fprintf(fid, 'Run: %s\nData: %s\nProcessing: %s\n', datestr(now), data_csv, proc_name);
fprintf(fid, 'Scans: %d; participants: %d\n', height(t), nSub);
fprintf(fid, 'Converters: %d (%d remained A+, %d reverters)\n', ...
        sum(is_conv), sum(is_conv & ~is_rev), sum(is_conv & is_rev));
fprintf(fid, 'Folds: %d, stratified by cohort x converter status; seed %d\n', K, master_seed);
fprintf(fid, 'Kernel fixed to full-sample value: %.3f\n', sk);
fprintf(fid, 'Bootstrap per fold: %d (B = %d)\n', run_bootstrap, B);
fprintf(fid, 'dt = %.2f, threshold = %g CL, maxi = %d, align_event = %s, truncate_aget0 = %s, extrap_years = max(adtime) per curve\n', ...
        dt, cp, mxi, align, truncate);
fprintf(fid, 'Total time: %.1f min\n', toc(tStart)/60);
fclose(fid);
fprintf('\nOutputs in: %s\n', output_dir);
end


% =========================================================================
% LOCAL: one fold (runs on a worker or in the client)
% =========================================================================
function out = runOneFold(job, dt, cp, mxi, sk, align, truncate, cl_grid, ...
                          run_bootstrap, B, scriptDir, silaPath)
    addpath(scriptDir); addpath(silaPath);
    rng(job.seed, 'twister');
    t0 = tic;
    fprintf('>>> fold %d: training %d scans / %d participants; %d converters held out\n', ...
            job.k, numel(job.train_age), numel(unique(job.train_subid)), numel(job.test_ids));

    % Single-pass model on the training folds
    [tsila, ~] = SILA(job.train_age, job.train_val, job.train_subid, dt, cp, mxi, sk);
    out.tsila  = tsila;
    out.t_grid = time_at_cl(tsila, cl_grid);
    out.ids    = job.test_ids;
    out.est    = align_to_curve(tsila, job.test_age, job.test_val, job.test_subid, ...
                                job.test_ids, align, truncate);
    fprintf('    fold %d single fit + alignment: %.1f s\n', job.k, toc(t0));

    nC = numel(job.test_ids);
    out.ci_lo = nan(nC,1); out.ci_hi = nan(nC,1);
    out.ci_med = nan(nC,1); out.ci_mean = nan(nC,1); out.ci_n = zeros(nC,1);
    if ~run_bootstrap; return; end

    % Bootstrap on the same training folds (settings as
    % sila_final_full_pooled_bootstrap.m), then align the held-out converters
    % to every replicate curve (as sila_realign_full_sample_final_full_pooled.m)
    [boot_tsila, ~, ~, ~, ~, ~] = SILA_GMM_hybrid_bootstrap_light( ...
        job.train_age, job.train_val, job.train_subid, dt, cp, mxi, B, ...
        'sk', sk, 'use_gmm', false, 'align_event', align, ...
        'truncate_aget0', truncate, 'extrap_years', 'max_adtime', ...
        'save_boot_data', false, 'save_boot_onsets', false, 'verbose', false);

    reps = unique(boot_tsila.bootstrap);
    reps = reps(reps ~= 0);
    est = nan(nC, numel(reps));
    for r = 1:numel(reps)
        tsila_b = boot_tsila(boot_tsila.bootstrap == reps(r), :);
        est(:, r) = align_to_curve(tsila_b, job.test_age, job.test_val, ...
                                   job.test_subid, job.test_ids, align, truncate);
    end
    out.ci_lo   = quantile(est, 0.025, 2);
    out.ci_hi   = quantile(est, 0.975, 2);
    out.ci_med  = median(est, 2, 'omitnan');
    out.ci_mean = mean(est, 2, 'omitnan');
    out.ci_n    = sum(~isnan(est), 2);
    fprintf('    fold %d bootstrap (%d replicates) done: %.1f min\n', ...
            job.k, numel(reps), toc(t0)/60);
end

% =========================================================================
% LOCAL: align participants to one curve; one EAOA (last scan) per id
% =========================================================================
function est = align_to_curve(tsila, age, val, subid, ids, align, truncate)
    est = nan(numel(ids), 1);
    try
        tout = SILA_estimate(tsila, age, val, subid, ...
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
% LOCAL: time from threshold (adtime) at given CL values (NaN outside range)
% =========================================================================
function out = time_at_cl(tsila, cl)
    [v, ia] = unique(tsila.val, 'stable');
    a = tsila.adtime(ia);
    [v, o] = sort(v);
    a = a(o);
    out = interp1(v, a, cl, 'linear', NaN);
end
