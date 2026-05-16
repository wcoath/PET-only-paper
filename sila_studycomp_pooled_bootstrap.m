function sila_studycomp_pooled_bootstrap()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');

wc = t(strcmp(t.proc, 'WC'),   :);
wcwm = t(strcmp(t.proc, 'WCWM'),   :);
study = t(strcmp(t.proc, 'SITE'),   :);

b = 1000;

% % Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

[boot_tsila_wc, boot_tdrs_wc, ~ , ~ , ci_table_wc, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc.age, wc.val, wc.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_wcwm, boot_tdrs_wcwm, ~ , ~ , ci_table_wcwm, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm.age, wcwm.val, wcwm.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_study, boot_tdrs_study, ~ , ~ , ci_table_study, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study.age, study.val, study.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

% [boot_tsila_wc_nm, boot_tdrs_wc_nm, boot_onsets_wc_nm, boot_data_wc_nm, ci_table_wc_nm] = SILA_hybrid_bootstrap( ...
%     wc_nomcsa.age, wc_nomcsa.val, wc_nomcsa.subid, 0.25, 20, 200, b, 'truncate_aget0','no');
% 
% [boot_tsila_wcwm_nm, boot_tdrs_wcwm_nm, boot_onsets_wcwm_nm, boot_data_wcwm_nm, ci_table_wcwm_nm] = SILA_hybrid_bootstrap( ...
%     wcwm_nomcsa.age, wcwm_nomcsa.val, wcwm_nomcsa.subid, 0.25, 20, 200, b, 'truncate_aget0','no');


writetable(boot_tsila_wc,  fullfile(output_dir, 'studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc,   fullfile(output_dir, 'studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc,    fullfile(output_dir, 'studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm,  fullfile(output_dir, 'studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm,   fullfile(output_dir, 'studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm,    fullfile(output_dir, 'studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study,  fullfile(output_dir, 'studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study,   fullfile(output_dir, 'studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study,    fullfile(output_dir, 'studycomp_study_fulldata_pooled_ci_table.csv'));

% writetable(boot_tsila_wc_nm,  fullfile(output_dir, 'wc_fulldata_poolednomcsa_boot_tsila.csv'));
% writetable(boot_tdrs_wc_nm,   fullfile(output_dir, 'wc_fulldata_poolednomcsa_boot_tdrs.csv'));
% writetable(boot_onsets_wc_nm, fullfile(output_dir, 'wc_fulldata_poolednomcsa_boot_onsets.csv'));
% writetable(boot_data_wc_nm,   fullfile(output_dir, 'wc_fulldata_poolednomcsa_boot_data.csv'));
% writetable(ci_table_wc_nm,    fullfile(output_dir, 'wc_fulldata_poolednomcsa_ci_table.csv'));
% 
% writetable(boot_tsila_wcwm_nm,  fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_boot_tsila.csv'));
% writetable(boot_tdrs_wcwm_nm,   fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_boot_tdrs.csv'));
% writetable(boot_onsets_wcwm_nm, fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_boot_onsets.csv'));
% writetable(boot_data_wcwm_nm,   fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_boot_data.csv'));
% writetable(ci_table_wcwm_nm,    fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_ci_table.csv'));