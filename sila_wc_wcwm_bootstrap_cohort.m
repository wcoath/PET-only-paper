function sila_wc_wcwm_bootstrap_cohort()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_nomcsa.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');
wcwm   = t(strcmp(t.proc, 'WCWM'),   :);
wc   = t(strcmp(t.proc, 'WC'),   :);

wc_adni = wc(strcmp(wc.cohort, 'ADNI'), :);
wc_oasis = wc(strcmp(wc.cohort, 'OASIS'), :);
wc_wisc = wc(strcmp(wc.cohort, 'WISC'), :);
% wc_mcsa = wc(strcmp(wc.cohort, 'MCSA'), :);
% wc_nomcsa = wc(~strcmp(wc.cohort, 'MCSA'), :);
wc_noadni = wc(~strcmp(wc.cohort, 'ADNI'), :);
% 
wcwm_adni = wcwm(strcmp(wcwm.cohort, 'ADNI'), :);
wcwm_oasis = wcwm(strcmp(wcwm.cohort, 'OASIS'), :);
wcwm_wisc = wcwm(strcmp(wcwm.cohort, 'WISC'), :);
% wcwm_mcsa = wcwm(strcmp(wcwm.cohort, 'MCSA'), :);
% wcwm_nomcsa = wcwm(~strcmp(wcwm.cohort, 'MCSA'), :);
wcwm_noadni = wcwm(~strcmp(wcwm.cohort, 'ADNI'), :);

cp = 20;
b = 1000;


[boot_tsila_wc_a, boot_tdrs_wc_a, ~ , ~ , ci_table_wc_a, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_adni.age, wc_adni.val, wc_adni.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_o, boot_tdrs_wc_o, ~ , ~ , ci_table_wc_o, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_oasis.age, wc_oasis.val, wc_oasis.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_w, boot_tdrs_wc_w, ~ , ~ , ci_table_wc_w, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_wisc.age, wc_wisc.val, wc_wisc.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
% [boot_tsila_wc_m, boot_tdrs_wc_m, boot_onsets_wc_m, boot_data_wc_m, ci_table_wc_m] = SILA_hybrid_bootstrap( ...
%     wc_mcsa.age, wc_mcsa.val, wc_mcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
% [boot_tsila_wc_nm, boot_tdrs_wc_nm, boot_onsets_wc_nm, boot_data_wc_nm, ci_table_wc_nm] = SILA_hybrid_bootstrap( ...
%     wc_nomcsa.age, wc_nomcsa.val, wc_nomcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
[boot_tsila_wc_na, boot_tdrs_wc_na, ~ , ~ , ci_table_wc_na, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_noadni.age, wc_noadni.val, wc_noadni.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_wcwm_a, boot_tdrs_wcwm_a, ~ , ~ , ci_table_wcwm_a, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_adni.age, wcwm_adni.val, wcwm_adni.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_o, boot_tdrs_wcwm_o, ~ , ~ , ci_table_wcwm_o, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_oasis.age, wcwm_oasis.val, wcwm_oasis.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_w, boot_tdrs_wcwm_w, ~ , ~ , ci_table_wcwm_w, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_wisc.age, wcwm_wisc.val, wcwm_wisc.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
% [boot_tsila_wcwm_m, boot_tdrs_wcwm_m, boot_onsets_wcwm_m, boot_data_wcwm_m, ci_table_wcwm_m] = SILA_hybrid_bootstrap( ...
%     wcwm_mcsa.age, wcwm_mcsa.val, wcwm_mcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
% [boot_tsila_wcwm_nm, boot_tdrs_wcwm_nm, boot_onsets_wcwm_nm, boot_data_wcwm_nm, ci_table_wcwm_nm] = SILA_hybrid_bootstrap( ...
%     wcwm_nomcsa.age, wcwm_nomcsa.val, wcwm_nomcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
[boot_tsila_wcwm_na, boot_tdrs_wcwm_na, ~ , ~ , ci_table_wcwm_na, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_noadni.age, wcwm_noadni.val, wcwm_noadni.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';


% WC
writetable(boot_tsila_wc_a,  fullfile(output_dir, 'wc_adni_boot_tsila.csv'));
writetable(boot_tdrs_wc_a,   fullfile(output_dir, 'wc_adni_boot_tdrs.csv'));
writetable(ci_table_wc_a,    fullfile(output_dir, 'wc_adni_ci_table.csv'));

writetable(boot_tsila_wc_o,  fullfile(output_dir, 'wc_oasis_boot_tsila.csv'));
writetable(boot_tdrs_wc_o,   fullfile(output_dir, 'wc_oasis_boot_tdrs.csv'));
writetable(ci_table_wc_o,    fullfile(output_dir, 'wc_oasis_ci_table.csv'));

writetable(boot_tsila_wc_w,  fullfile(output_dir, 'wc_wisc_boot_tsila.csv'));
writetable(boot_tdrs_wc_w,   fullfile(output_dir, 'wc_wisc_boot_tdrs.csv'));
writetable(ci_table_wc_w,    fullfile(output_dir, 'wc_wisc_ci_table.csv'));

% writetable(boot_tsila_wc_m,  fullfile(output_dir, 'wc_mcsa_boot_tsila.csv'));
% writetable(boot_tdrs_wc_m,   fullfile(output_dir, 'wc_mcsa_boot_tdrs.csv'));
% writetable(boot_onsets_wc_m, fullfile(output_dir, 'wc_mcsa_boot_onsets.csv'));
% writetable(boot_data_wc_m,   fullfile(output_dir, 'wc_mcsa_boot_data.csv'));
% writetable(ci_table_wc_m,    fullfile(output_dir, 'wc_mcsa_ci_table.csv'));
% 
% writetable(boot_tsila_wc_nm,  fullfile(output_dir, 'wc_nomcsa_boot_tsila.csv'));
% writetable(boot_tdrs_wc_nm,   fullfile(output_dir, 'wc_nomcsa_boot_tdrs.csv'));
% writetable(boot_onsets_wc_nm, fullfile(output_dir, 'wc_nomcsa_boot_onsets.csv'));
% writetable(boot_data_wc_nm,   fullfile(output_dir, 'wc_nomcsa_boot_data.csv'));
% writetable(ci_table_wc_nm,    fullfile(output_dir, 'wc_nomcsa_ci_table.csv'));

writetable(boot_tsila_wc_na,  fullfile(output_dir, 'wc_noadni_boot_tsila.csv'));
writetable(boot_tdrs_wc_na,   fullfile(output_dir, 'wc_noadni_boot_tdrs.csv'));
writetable(ci_table_wc_na,    fullfile(output_dir, 'wc_noadni_ci_table.csv'));

% WCWM
writetable(boot_tsila_wcwm_a,  fullfile(output_dir, 'wcwm_adni_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_a,   fullfile(output_dir, 'wcwm_adni_boot_tdrs.csv'));
writetable(ci_table_wcwm_a,    fullfile(output_dir, 'wcwm_adni_ci_table.csv'));

writetable(boot_tsila_wcwm_o,  fullfile(output_dir, 'wcwm_oasis_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_o,   fullfile(output_dir, 'wcwm_oasis_boot_tdrs.csv'));
writetable(ci_table_wcwm_o,    fullfile(output_dir, 'wcwm_oasis_ci_table.csv'));

writetable(boot_tsila_wcwm_w,  fullfile(output_dir, 'wcwm_wisc_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_w,   fullfile(output_dir, 'wcwm_wisc_boot_tdrs.csv'));
writetable(ci_table_wcwm_w,    fullfile(output_dir, 'wcwm_wisc_ci_table.csv'));
% 
% writetable(boot_tsila_wcwm_m,  fullfile(output_dir, 'wcwm_mcsa_boot_tsila.csv'));
% writetable(boot_tdrs_wcwm_m,   fullfile(output_dir, 'wcwm_mcsa_boot_tdrs.csv'));
% writetable(boot_onsets_wcwm_m, fullfile(output_dir, 'wcwm_mcsa_boot_onsets.csv'));
% writetable(boot_data_wcwm_m,   fullfile(output_dir, 'wcwm_mcsa_boot_data.csv'));
% writetable(ci_table_wcwm_m,    fullfile(output_dir, 'wcwm_mcsa_ci_table.csv'));
% 
% writetable(boot_tsila_wcwm_nm,  fullfile(output_dir, 'wcwm_nomcsa_boot_tsila.csv'));
% writetable(boot_tdrs_wcwm_nm,   fullfile(output_dir, 'wcwm_nomcsa_boot_tdrs.csv'));
% writetable(boot_onsets_wcwm_nm, fullfile(output_dir, 'wcwm_nomcsa_boot_onsets.csv'));
% writetable(boot_data_wcwm_nm,   fullfile(output_dir, 'wcwm_nomcsa_boot_data.csv'));
% writetable(ci_table_wcwm_nm,    fullfile(output_dir, 'wcwm_nomcsa_ci_table.csv'));
% 
writetable(boot_tsila_wcwm_na,  fullfile(output_dir, 'wcwm_noadni_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_na,   fullfile(output_dir, 'wcwm_noadni_boot_tdrs.csv'));
writetable(ci_table_wcwm_na,    fullfile(output_dir, 'wcwm_noadni_ci_table.csv'));
