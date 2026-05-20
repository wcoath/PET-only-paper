function sila_studycomp_pooled_pet_age_bootstrap()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_agequartile.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc','pet_age_quartile',}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');

wc = t(strcmp(t.proc, 'TEMPOS-WC'),   :);
wcwm = t(strcmp(t.proc, 'TEMPOS-COMP'),   :);
study = t(strcmp(t.proc, 'Study-specific'),   :);

wc_q1 = wc(strcmp(wc.pet_age_quartile, 'Q1'),   :);
wc_q2 = wc(strcmp(wc.pet_age_quartile, 'Q2'),   :);
wc_q3 = wc(strcmp(wc.pet_age_quartile, 'Q3'),   :);
wc_q4 = wc(strcmp(wc.pet_age_quartile, 'Q4'),   :);

wcwm_q1 = wcwm(strcmp(wcwm.pet_age_quartile, 'Q1'),   :);
wcwm_q2 = wcwm(strcmp(wcwm.pet_age_quartile, 'Q2'),   :);
wcwm_q3 = wcwm(strcmp(wcwm.pet_age_quartile, 'Q3'),   :);
wcwm_q4 = wcwm(strcmp(wcwm.pet_age_quartile, 'Q4'),   :);

study_q1 = study(strcmp(study.pet_age_quartile, 'Q1'),   :);
study_q2 = study(strcmp(study.pet_age_quartile, 'Q2'),   :);
study_q3 = study(strcmp(study.pet_age_quartile, 'Q3'),   :);
study_q4 = study(strcmp(study.pet_age_quartile, 'Q4'),   :);

b = 1000;

% % Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

[boot_tsila_wc_q1, boot_tdrs_wc_q1, ~ , ~ , ci_table_wc_q1, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_q1.age, wc_q1.val, wc_q1.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_q2, boot_tdrs_wc_q2, ~ , ~ , ci_table_wc_q2, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_q2.age, wc_q2.val, wc_q2.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_q3, boot_tdrs_wc_q3, ~ , ~ , ci_table_wc_q3, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_q3.age, wc_q3.val, wc_q3.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_q4, boot_tdrs_wc_q4, ~ , ~ , ci_table_wc_q4, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_q4.age, wc_q4.val, wc_q4.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_wcwm_q1, boot_tdrs_wcwm_q1, ~ , ~ , ci_table_wcwm_q1, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_q1.age, wcwm_q1.val, wcwm_q1.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_q2, boot_tdrs_wcwm_q2, ~ , ~ , ci_table_wcwm_q2, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_q2.age, wcwm_q2.val, wcwm_q2.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_q3, boot_tdrs_wcwm_q3, ~ , ~ , ci_table_wcwm_q3, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_q3.age, wcwm_q3.val, wcwm_q3.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_q4, boot_tdrs_wcwm_q4, ~ , ~ , ci_table_wcwm_q4, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_q4.age, wcwm_q4.val, wcwm_q4.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_study_q1, boot_tdrs_study_q1, ~ , ~ , ci_table_study_q1, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_q1.age, study_q1.val, study_q1.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_q2, boot_tdrs_study_q2, ~ , ~ , ci_table_study_q2, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_q2.age, study_q2.val, study_q2.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_q3, boot_tdrs_study_q3, ~ , ~ , ci_table_study_q3, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_q3.age, study_q3.val, study_q3.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_q4, boot_tdrs_study_q4, ~ , ~ , ci_table_study_q4, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_q4.age, study_q4.val, study_q4.subid, 0.25, 20, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

writetable(boot_tsila_wc_q1,  fullfile(output_dir, 'ageq1_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_q1,   fullfile(output_dir, 'ageq1_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_q1,    fullfile(output_dir, 'ageq1_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wc_q2,  fullfile(output_dir, 'ageq2_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_q2,   fullfile(output_dir, 'ageq2_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_q2,    fullfile(output_dir, 'ageq2_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wc_q3,  fullfile(output_dir, 'ageq3_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_q3,   fullfile(output_dir, 'ageq3_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_q3,    fullfile(output_dir, 'ageq3_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wc_q4,  fullfile(output_dir, 'ageq4_studycomp_wc_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wc_q4,   fullfile(output_dir, 'ageq4_studycomp_wc_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wc_q4,    fullfile(output_dir, 'ageq4_studycomp_wc_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_q1,  fullfile(output_dir, 'ageq1_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_q1,   fullfile(output_dir, 'ageq1_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_q1,    fullfile(output_dir, 'ageq1_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_q2,  fullfile(output_dir, 'ageq2_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_q2,   fullfile(output_dir, 'ageq2_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_q2,    fullfile(output_dir, 'ageq2_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_q3,  fullfile(output_dir, 'ageq3_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_q3,   fullfile(output_dir, 'ageq3_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_q3,    fullfile(output_dir, 'ageq3_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_wcwm_q4,  fullfile(output_dir, 'ageq4_studycomp_wcwm_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_q4,   fullfile(output_dir, 'ageq4_studycomp_wcwm_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_wcwm_q4,    fullfile(output_dir, 'ageq4_studycomp_wcwm_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_q1,  fullfile(output_dir, 'ageq1_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_q1,   fullfile(output_dir, 'ageq1_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_q1,    fullfile(output_dir, 'ageq1_studycomp_study_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_q2,  fullfile(output_dir, 'ageq2_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_q2,   fullfile(output_dir, 'ageq2_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_q2,    fullfile(output_dir, 'ageq2_studycomp_study_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_q3,  fullfile(output_dir, 'ageq3_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_q3,   fullfile(output_dir, 'ageq3_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_q3,    fullfile(output_dir, 'ageq3_studycomp_study_fulldata_pooled_ci_table.csv'));

writetable(boot_tsila_study_q4,  fullfile(output_dir, 'ageq4_studycomp_study_fulldata_pooled_boot_tsila.csv'));
writetable(boot_tdrs_study_q4,   fullfile(output_dir, 'ageq4_studycomp_study_fulldata_pooled_boot_tdrs.csv'));
writetable(ci_table_study_q4,    fullfile(output_dir, 'ageq4_studycomp_study_fulldata_pooled_ci_table.csv'));
