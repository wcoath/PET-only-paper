function sila_studycomp_pooled_apoe_sex_bootstrap()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc','sex','apoe4_status'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');

wc = t(strcmp(t.proc, 'TEMPOS-WC'),   :);
wcwm = t(strcmp(t.proc, 'TEMPOS-COMP'),   :);
study = t(strcmp(t.proc, 'Study-specific'),   :);

wc_f = wc(strcmp(wc.sex, 'Female'),   :);
wc_m = wc(strcmp(wc.sex, 'Male'),   :);
wc_c = wc(strcmp(wc.apoe4_status, 'carrier'),   :);
wc_nc = wc(strcmp(wc.apoe4_status, 'noncarrier'),   :);

wcwm_f = wcwm(strcmp(wcwm.sex, 'Female'),   :);
wcwm_m = wcwm(strcmp(wcwm.sex, 'Male'),   :);
wcwm_c = wcwm(strcmp(wcwm.apoe4_status, 'carrier'),   :);
wcwm_nc = wcwm(strcmp(wcwm.apoe4_status, 'noncarrier'),   :);

study_f = study(strcmp(study.sex, 'Female'),   :);
study_m = study(strcmp(study.sex, 'Male'),   :);
study_c = study(strcmp(study.apoe4_status, 'carrier'),   :);
study_nc = study(strcmp(study.apoe4_status, 'noncarrier'),   :);

b = 1000;

% % Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

[boot_tsila_wc_f, boot_tdrs_wc_f, ~ , ~ , ci_table_wc_f, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_f.age, wc_f.val, wc_f.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_m, boot_tdrs_wc_m, ~ , ~ , ci_table_wc_m, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_m.age, wc_m.val, wc_m.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_c, boot_tdrs_wc_c, ~ , ~ , ci_table_wc_c, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_c.age, wc_c.val, wc_c.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_nc, boot_tdrs_wc_nc, ~ , ~ , ci_table_wc_nc, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_nc.age, wc_nc.val, wc_nc.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_wcwm_f, boot_tdrs_wcwm_f, ~ , ~ , ci_table_wcwm_f, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_f.age, wcwm_f.val, wcwm_f.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_m, boot_tdrs_wcwm_m, ~ , ~ , ci_table_wcwm_m, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_m.age, wcwm_m.val, wcwm_m.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_c, boot_tdrs_wcwm_c, ~ , ~ , ci_table_wcwm_c, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_c.age, wcwm_c.val, wcwm_c.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_nc, boot_tdrs_wcwm_nc, ~ , ~ , ci_table_wcwm_nc, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_nc.age, wcwm_nc.val, wcwm_nc.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_study_f, boot_tdrs_study_f, ~ , ~ , ci_table_study_f, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_f.age, study_f.val, study_f.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_m, boot_tdrs_study_m, ~ , ~ , ci_table_study_m, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_m.age, study_m.val, study_m.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_c, boot_tdrs_study_c, ~ , ~ , ci_table_study_c, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_c.age, study_c.val, study_c.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_nc, boot_tdrs_study_nc, ~ , ~ , ci_table_study_nc, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_nc.age, study_nc.val, study_nc.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

writetable(boot_tsila_wc_f,  fullfile(output_dir, 'female_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_f,   fullfile(output_dir, 'female_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_f,    fullfile(output_dir, 'female_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wc_m,  fullfile(output_dir, 'male_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_m,   fullfile(output_dir, 'male_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_m,    fullfile(output_dir, 'male_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wc_c,  fullfile(output_dir, 'carrier_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_c,   fullfile(output_dir, 'carrier_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_c,    fullfile(output_dir, 'carrier_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wc_nc,  fullfile(output_dir, 'noncarrier_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_nc,   fullfile(output_dir, 'noncarrier_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_nc,    fullfile(output_dir, 'noncarrier_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_f,  fullfile(output_dir, 'female_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_f,   fullfile(output_dir, 'female_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_f,    fullfile(output_dir, 'female_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_m,  fullfile(output_dir, 'male_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_m,   fullfile(output_dir, 'male_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_m,    fullfile(output_dir, 'male_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_c,  fullfile(output_dir, 'carrier_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_c,   fullfile(output_dir, 'carrier_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_c,    fullfile(output_dir, 'carrier_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_nc,  fullfile(output_dir, 'noncarrier_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_nc,   fullfile(output_dir, 'noncarrier_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_nc,    fullfile(output_dir, 'noncarrier_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_f,  fullfile(output_dir, 'female_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_f,   fullfile(output_dir, 'female_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_f,    fullfile(output_dir, 'female_studycomp_study_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_m,  fullfile(output_dir, 'male_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_m,   fullfile(output_dir, 'male_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_m,    fullfile(output_dir, 'male_studycomp_study_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_c,  fullfile(output_dir, 'carrier_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_c,   fullfile(output_dir, 'carrier_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_c,    fullfile(output_dir, 'carrier_studycomp_study_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_nc,  fullfile(output_dir, 'noncarrier_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_nc,   fullfile(output_dir, 'noncarrier_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_nc,    fullfile(output_dir, 'noncarrier_studycomp_study_fulldata_pooled_ci_table.csv'));
