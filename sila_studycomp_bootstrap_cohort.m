function sila_studycomp_bootstrap_cohort()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');
wcwm   = t(strcmp(t.proc, 'WCWM'),   :);
wc   = t(strcmp(t.proc, 'WC'),   :);
study   = t(strcmp(t.proc, 'SITE'),   :);

wc_adni = wc(strcmp(wc.cohort, 'ADNI'), :);
wc_oasis = wc(strcmp(wc.cohort, 'OASIS'), :);
wc_wisc = wc(strcmp(wc.cohort, 'WISC'), :);
wc_noadni = wc(~strcmp(wc.cohort, 'ADNI'), :);

wcwm_adni = wcwm(strcmp(wcwm.cohort, 'ADNI'), :);
wcwm_oasis = wcwm(strcmp(wcwm.cohort, 'OASIS'), :);
wcwm_wisc = wcwm(strcmp(wcwm.cohort, 'WISC'), :);
wcwm_noadni = wcwm(~strcmp(wcwm.cohort, 'ADNI'), :);

study_adni = study(strcmp(study.cohort, 'ADNI'), :);
study_oasis = study(strcmp(study.cohort, 'OASIS'), :);
study_wisc = study(strcmp(study.cohort, 'WISC'), :);
study_noadni = study(~strcmp(study.cohort, 'ADNI'), :);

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
[boot_tsila_wcwm_na, boot_tdrs_wcwm_na, ~ , ~ , ci_table_wcwm_na, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_noadni.age, wcwm_noadni.val, wcwm_noadni.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_study_a, boot_tdrs_study_a, ~ , ~ , ci_table_study_a, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_adni.age, study_adni.val, study_adni.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_o, boot_tdrs_study_o, ~ , ~ , ci_table_study_o, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_oasis.age, study_oasis.val, study_oasis.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_w, boot_tdrs_study_w, ~ , ~ , ci_table_study_w, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_wisc.age, study_wisc.val, study_wisc.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_na, boot_tdrs_study_na, ~ , ~ , ci_table_study_na, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_noadni.age, study_noadni.val, study_noadni.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';


% WC
writetable(boot_tsila_wc_a,  fullfile(output_dir, 'studycomp_wc_adni_boot_tsila.csv'));
writetable(boot_tdrs_wc_a,   fullfile(output_dir, 'studycomp_wc_adni_boot_tdrs.csv'));
writetable(ci_table_wc_a,    fullfile(output_dir, 'studycomp_wc_adni_ci_table.csv'));

writetable(boot_tsila_wc_o,  fullfile(output_dir, 'studycomp_wc_oasis_boot_tsila.csv'));
writetable(boot_tdrs_wc_o,   fullfile(output_dir, 'studycomp_wc_oasis_boot_tdrs.csv'));
writetable(ci_table_wc_o,    fullfile(output_dir, 'studycomp_wc_oasis_ci_table.csv'));

writetable(boot_tsila_wc_w,  fullfile(output_dir, 'studycomp_wc_wisc_boot_tsila.csv'));
writetable(boot_tdrs_wc_w,   fullfile(output_dir, 'studycomp_wc_wisc_boot_tdrs.csv'));
writetable(ci_table_wc_w,    fullfile(output_dir, 'studycomp_wc_wisc_ci_table.csv'));

writetable(boot_tsila_wc_na,  fullfile(output_dir, 'studycomp_wc_noadni_boot_tsila.csv'));
writetable(boot_tdrs_wc_na,   fullfile(output_dir, 'studycomp_wc_noadni_boot_tdrs.csv'));
writetable(ci_table_wc_na,    fullfile(output_dir, 'studycomp_wc_noadni_ci_table.csv'));

% WCWM
writetable(boot_tsila_wcwm_a,  fullfile(output_dir, 'studycomp_wcwm_adni_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_a,   fullfile(output_dir, 'studycomp_wcwm_adni_boot_tdrs.csv'));
writetable(ci_table_wcwm_a,    fullfile(output_dir, 'studycomp_wcwm_adni_ci_table.csv'));

writetable(boot_tsila_wcwm_o,  fullfile(output_dir, 'studycomp_wcwm_oasis_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_o,   fullfile(output_dir, 'studycomp_wcwm_oasis_boot_tdrs.csv'));
writetable(ci_table_wcwm_o,    fullfile(output_dir, 'studycomp_wcwm_oasis_ci_table.csv'));

writetable(boot_tsila_wcwm_w,  fullfile(output_dir, 'studycomp_wcwm_wisc_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_w,   fullfile(output_dir, 'studycomp_wcwm_wisc_boot_tdrs.csv'));
writetable(ci_table_wcwm_w,    fullfile(output_dir, 'studycomp_wcwm_wisc_ci_table.csv'));

writetable(boot_tsila_wcwm_na,  fullfile(output_dir, 'studycomp_wcwm_noadni_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_na,   fullfile(output_dir, 'studycomp_wcwm_noadni_boot_tdrs.csv'));
writetable(ci_table_wcwm_na,    fullfile(output_dir, 'studycomp_wcwm_noadni_ci_table.csv'));

% STUDY
writetable(boot_tsila_study_a,  fullfile(output_dir, 'studycomp_study_adni_boot_tsila.csv'));
writetable(boot_tdrs_study_a,   fullfile(output_dir, 'studycomp_study_adni_boot_tdrs.csv'));
writetable(ci_table_study_a,    fullfile(output_dir, 'studycomp_study_adni_ci_table.csv'));

writetable(boot_tsila_study_o,  fullfile(output_dir, 'studycomp_study_oasis_boot_tsila.csv'));
writetable(boot_tdrs_study_o,   fullfile(output_dir, 'studycomp_study_oasis_boot_tdrs.csv'));
writetable(ci_table_study_o,    fullfile(output_dir, 'studycomp_study_oasis_ci_table.csv'));

writetable(boot_tsila_study_w,  fullfile(output_dir, 'studycomp_study_wisc_boot_tsila.csv'));
writetable(boot_tdrs_study_w,   fullfile(output_dir, 'studycomp_study_wisc_boot_tdrs.csv'));
writetable(ci_table_study_w,    fullfile(output_dir, 'studycomp_study_wisc_ci_table.csv'));

writetable(boot_tsila_study_na,  fullfile(output_dir, 'studycomp_study_noadni_boot_tsila.csv'));
writetable(boot_tdrs_study_na,   fullfile(output_dir, 'studycomp_study_noadni_boot_tdrs.csv'));
writetable(ci_table_study_na,    fullfile(output_dir, 'studycomp_study_noadni_ci_table.csv'));
