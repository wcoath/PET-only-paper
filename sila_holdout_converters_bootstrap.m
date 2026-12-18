function sila_holdout_converters_bootstrap()
% SILA_HOLDOUT_CONVERTERS_BOOTSTRAP
%
% Bootstrap companion to sila_holdout_converters_single.m (run that first:
% this script reads its converter list).
%
% 1. Fits the pooled TEMPOS-COMP bootstrap (SILA_GMM_hybrid_bootstrap_light,
%    same settings as sila_final_full_pooled_bootstrap.m) on the training set
%    with all observed converters removed. The smoothing kernel is fixed to
%    the full-sample value, as in the published bootstrap (sk_mode = preopt).
% 2. Re-aligns the held-out converters to every replicate curve, as in
%    sila_realign_full_sample_final_full_pooled.m (align_event = 'last',
%    truncate_aget0 = 'yes', extrap_years = max(adtime) of each replicate),
%    so every converter has one estimate per replicate.
%
% Only TEMPOS-COMP is run. No parallel pool is needed (one job).
%
% Outputs (in output_dir):
%   wcwm_holdout_bootstrap_boot_tsila.csv       replicate curves
%   wcwm_holdout_bootstrap_converter_onsets.csv long: subid, estaget0, bootstrap
%   wcwm_holdout_bootstrap_converter_ci_table.csv
%       one row per converter: subid, mean, median, lower, upper, ci_length, n_rep

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')
% SILA_GMM_hybrid_bootstrap_light.m must be on the path (it is called the
% same way as in sila_final_full_pooled_bootstrap.m). Add its folder here if
% it is not in the SILA folder or this script's folder.
addpath(fileparts(mfilename('fullpath')));

% =========================================================================
% CONFIGURATION  (matches sila_final_full_pooled_bootstrap.m)
% =========================================================================
data_csv = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/' ...
            'PETonly_clock_paper/data/' ...
            'MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv'];
full_tdrs  = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/' ...
              'output/final_full_pooled_models/wcwm_final_pooled_single_tdrs.csv'];
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/holdout_converters';
conv_file  = fullfile(output_dir, 'wcwm_holdout_converters_list.csv');

proc_name   = 'TEMPOS-COMP';
B           = 1000;
dt          = 0.25;
cp          = 20;
mxi         = 200;
align       = 'last';
truncate    = 'yes';
extrap      = 'max_adtime';
master_seed = 20260609 + 100;   % differs from the published bootstrap's seed

% =========================================================================
% LOAD DATA AND SPLIT
% =========================================================================
t = readtable(data_csv);
t = t(t.drop_flag == 0, :);
t = t(:, {'subid','pet_age','cl','tracer','cohort','proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');
t = t(strcmp(t.proc, proc_name), :);
t = t(~isnan(t.age) & ~isnan(t.val), :);

if ~exist(conv_file, 'file')
    error('Converter list not found (%s). Run sila_holdout_converters_single.m first.', conv_file);
end
conv     = readtable(conv_file);
conv_ids = conv.subid;
is_conv_row = ismember(t.subid, conv_ids);
train = t(~is_conv_row, :);
test  = t( is_conv_row, :);
fprintf('Training: %d scans, %d participants; held out: %d converters (%d scans)\n', ...
        height(train), numel(unique(train.subid)), numel(conv_ids), height(test));

tdrs_full = readtable(full_tdrs);
sk = tdrs_full.skern(1);
fprintf('Smoothing kernel fixed to full-sample value: sk = %.3f\n', sk);

% =========================================================================
% BOOTSTRAP ON THE TRAINING SET
% =========================================================================
rng(master_seed, 'twister');
t0 = tic;
[boot_tsila, ~, ~, ~, ~, ~] = SILA_GMM_hybrid_bootstrap_light( ...
        train.age, train.val, train.subid, ...
        dt, cp, mxi, B, ...
        'sk',               sk, ...
        'use_gmm',          false, ...
        'align_event',      align, ...
        'truncate_aget0',   truncate, ...
        'extrap_years',     extrap, ...
        'save_boot_data',   false, ...
        'save_boot_onsets', false, ...
        'verbose',          true);
fprintf('Bootstrap done in %.1f min\n', toc(t0) / 60);
writetable(boot_tsila, fullfile(output_dir, 'wcwm_holdout_bootstrap_boot_tsila.csv'));

% =========================================================================
% RE-ALIGN THE HELD-OUT CONVERTERS TO EVERY REPLICATE CURVE
% =========================================================================
reps = unique(boot_tsila.bootstrap);
reps = reps(reps ~= 0);
nRep = numel(reps);
nC   = numel(conv_ids);
est  = nan(nC, nRep);

[ukeys, ~, kidx] = unique(boot_tsila.bootstrap);
t1 = tic;
for r = 1:nRep
    tsila_b = boot_tsila(kidx == find(ukeys == reps(r)), :);
    try
        tout = SILA_estimate(tsila_b, test.age, test.val, test.subid, ...
            'align_event',    align, ...
            'extrap_years',   max(tsila_b.adtime), ...
            'truncate_aget0', truncate);
        [~, ia] = unique(tout.subid, 'last');
        tflat = tout(ia, {'subid','estaget0'});
        [tf, loc] = ismember(conv_ids, tflat.subid);
        est(tf, r) = tflat.estaget0(loc(tf));
    catch ME
        if r <= 3
            fprintf('  rep %d align failed: %s\n', reps(r), ME.message);
        end
    end
    if mod(r, 100) == 0
        fprintf('  aligned %d / %d replicates (%.1f s)\n', r, nRep, toc(t1));
    end
end

onsets_long = table(repmat(conv_ids, nRep, 1), est(:), repelem(reps(:), nC), ...
    'VariableNames', {'subid','estaget0','bootstrap'});
writetable(onsets_long, fullfile(output_dir, 'wcwm_holdout_bootstrap_converter_onsets.csv'));

ci_table = table(conv_ids, ...
    mean(est, 2, 'omitnan'), median(est, 2, 'omitnan'), ...
    quantile(est, 0.025, 2), quantile(est, 0.975, 2), ...
    quantile(est, 0.975, 2) - quantile(est, 0.025, 2), ...
    sum(~isnan(est), 2), ...
    'VariableNames', {'subid','mean','median','lower','upper','ci_length','n_rep'});
writetable(ci_table, fullfile(output_dir, 'wcwm_holdout_bootstrap_converter_ci_table.csv'));

fprintf('Done. %d converters x %d replicates. Outputs in %s\n', nC, nRep, output_dir);
end
