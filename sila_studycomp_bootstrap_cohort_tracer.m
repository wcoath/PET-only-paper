function sila_studycomp_bootstrap_cohort_tracer()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');

wc   = t(strcmp(t.proc, 'WC'),   :);
wcwm   = t(strcmp(t.proc, 'WCWM'),   :);
study   = t(strcmp(t.proc, 'SITE'),   :);

wc_adni_fbp = wc(strcmp(wc.cohort, 'ADNI') & strcmp(wc.tracer, 'FBP'), :);
wc_adni_fbb = wc(strcmp(wc.cohort, 'ADNI') & strcmp(wc.tracer, 'FBB'), :);
wc_oasis_pib = wc(strcmp(wc.cohort, 'OASIS') & strcmp(wc.tracer, 'PiB'), :);
wc_oasis_fbp = wc(strcmp(wc.cohort, 'OASIS') & strcmp(wc.tracer, 'FBP'), :);
wc_wisc_pib = wc(strcmp(wc.cohort, 'WISC') & strcmp(wc.tracer, 'PiB'), :);

wcwm_adni_fbp = wcwm(strcmp(wcwm.cohort, 'ADNI') & strcmp(wcwm.tracer, 'FBP'), :);
wcwm_adni_fbb = wcwm(strcmp(wcwm.cohort, 'ADNI') & strcmp(wcwm.tracer, 'FBB'), :);
wcwm_oasis_pib = wcwm(strcmp(wcwm.cohort, 'OASIS') & strcmp(wcwm.tracer, 'PiB'), :);
wcwm_oasis_fbp = wcwm(strcmp(wcwm.cohort, 'OASIS') & strcmp(wcwm.tracer, 'FBP'), :);
wcwm_wisc_pib = wcwm(strcmp(wcwm.cohort, 'WISC') & strcmp(wcwm.tracer, 'PiB'), :);

study_adni_fbp = study(strcmp(study.cohort, 'ADNI') & strcmp(study.tracer, 'FBP'), :);
study_adni_fbb = study(strcmp(study.cohort, 'ADNI') & strcmp(study.tracer, 'FBB'), :);
study_oasis_pib = study(strcmp(study.cohort, 'OASIS') & strcmp(study.tracer, 'PiB'), :);
study_oasis_fbp = study(strcmp(study.cohort, 'OASIS') & strcmp(study.tracer, 'FBP'), :);
study_wisc_pib = study(strcmp(study.cohort, 'WISC') & strcmp(study.tracer, 'PiB'), :);

cp = 20;
b = 1000;

[boot_tsila_wc_a_fbp, boot_tdrs_wc_a_fbp, ~ , ~ , ci_table_wc_a_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_adni_fbp.age, wc_adni_fbp.val, wc_adni_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_a_fbb, boot_tdrs_wc_a_fbb, ~ , ~ , ci_table_wc_a_fbb, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_adni_fbb.age, wc_adni_fbb.val, wc_adni_fbb.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_o_pib, boot_tdrs_wc_o_pib, ~ , ~ , ci_table_wc_o_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_oasis_pib.age, wc_oasis_pib.val, wc_oasis_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_o_fbp, boot_tdrs_wc_o_fbp, ~ , ~ , ci_table_wc_o_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_oasis_fbp.age, wc_oasis_fbp.val, wc_oasis_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_w_pib, boot_tdrs_wc_w_pib, ~ , ~ , ci_table_wc_w_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_wisc_pib.age, wc_wisc_pib.val, wc_wisc_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);


[boot_tsila_wcwm_a_fbp, boot_tdrs_wcwm_a_fbp, ~ , ~ , ci_table_wcwm_a_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_adni_fbp.age, wcwm_adni_fbp.val, wcwm_adni_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_a_fbb, boot_tdrs_wcwm_a_fbb, ~ , ~ , ci_table_wcwm_a_fbb, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_adni_fbb.age, wcwm_adni_fbb.val, wcwm_adni_fbb.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_o_pib, boot_tdrs_wcwm_o_pib, ~ , ~ , ci_table_wcwm_o_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_oasis_pib.age, wcwm_oasis_pib.val, wcwm_oasis_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_o_fbp, boot_tdrs_wcwm_o_fbp, ~ , ~ , ci_table_wcwm_o_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_oasis_fbp.age, wcwm_oasis_fbp.val, wcwm_oasis_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_w_pib, boot_tdrs_wcwm_w_pib, ~ , ~ , ci_table_wcwm_w_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_wisc_pib.age, wcwm_wisc_pib.val, wcwm_wisc_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_study_a_fbp, boot_tdrs_study_a_fbp, ~ , ~ , ci_table_study_a_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_adni_fbp.age, study_adni_fbp.val, study_adni_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_a_fbb, boot_tdrs_study_a_fbb, ~ , ~ , ci_table_study_a_fbb, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_adni_fbb.age, study_adni_fbb.val, study_adni_fbb.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_o_pib, boot_tdrs_study_o_pib, ~ , ~ , ci_table_study_o_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_oasis_pib.age, study_oasis_pib.val, study_oasis_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_o_fbp, boot_tdrs_study_o_fbp, ~ , ~ , ci_table_study_o_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_oasis_fbp.age, study_oasis_fbp.val, study_oasis_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_w_pib, boot_tdrs_study_w_pib, ~ , ~ , ci_table_study_w_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_wisc_pib.age, study_wisc_pib.val, study_wisc_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(boot_tsila_wc_a_fbp,  fullfile(output_dir, 'studycomp_wc_adni_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_a_fbp,   fullfile(output_dir, 'studycomp_wc_adni_fbp_boot_tdrs.csv'));
writetable(ci_table_wc_a_fbp,    fullfile(output_dir, 'studycomp_wc_adni_fbp_ci_table.csv'));

writetable(boot_tsila_wc_a_fbb,  fullfile(output_dir, 'studycomp_wc_adni_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wc_a_fbb,   fullfile(output_dir, 'studycomp_wc_adni_fbb_boot_tdrs.csv'));
writetable(ci_table_wc_a_fbb,    fullfile(output_dir, 'studycomp_wc_adni_fbb_ci_table.csv'));

writetable(boot_tsila_wc_o_pib,  fullfile(output_dir, 'studycomp_wc_oasis_pib_boot_tsila.csv'));
writetable(boot_tdrs_wc_o_pib,   fullfile(output_dir, 'studycomp_wc_oasis_pib_boot_tdrs.csv'));
writetable(ci_table_wc_o_pib,    fullfile(output_dir, 'studycomp_wc_oasis_pib_ci_table.csv'));

writetable(boot_tsila_wc_o_fbp,  fullfile(output_dir, 'studycomp_wc_oasis_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_o_fbp,   fullfile(output_dir, 'studycomp_wc_oasis_fbp_boot_tdrs.csv'));
writetable(ci_table_wc_o_fbp,    fullfile(output_dir, 'studycomp_wc_oasis_fbp_ci_table.csv'));

writetable(boot_tsila_wc_w_pib,  fullfile(output_dir, 'studycomp_wc_wisc_pib_boot_tsila.csv'));
writetable(boot_tdrs_wc_w_pib,   fullfile(output_dir, 'studycomp_wc_wisc_pib_boot_tdrs.csv'));
writetable(ci_table_wc_w_pib,    fullfile(output_dir, 'studycomp_wc_wisc_pib_ci_table.csv'));

% WCWM
writetable(boot_tsila_wcwm_a_fbp,  fullfile(output_dir, 'studycomp_wcwm_adni_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_a_fbp,   fullfile(output_dir, 'studycomp_wcwm_adni_fbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_a_fbp,    fullfile(output_dir, 'studycomp_wcwm_adni_fbp_ci_table.csv'));

writetable(boot_tsila_wcwm_a_fbb,  fullfile(output_dir, 'studycomp_wcwm_adni_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_a_fbb,   fullfile(output_dir, 'studycomp_wcwm_adni_fbb_boot_tdrs.csv'));
writetable(ci_table_wcwm_a_fbb,    fullfile(output_dir, 'studycomp_wcwm_adni_fbb_ci_table.csv'));

writetable(boot_tsila_wcwm_o_pib,  fullfile(output_dir, 'studycomp_wcwm_oasis_pib_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_o_pib,   fullfile(output_dir, 'studycomp_wcwm_oasis_pib_boot_tdrs.csv'));
writetable(ci_table_wcwm_o_pib,    fullfile(output_dir, 'studycomp_wcwm_oasis_pib_ci_table.csv'));

writetable(boot_tsila_wcwm_o_fbp,  fullfile(output_dir, 'studycomp_wcwm_oasis_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_o_fbp,   fullfile(output_dir, 'studycomp_wcwm_oasis_fbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_o_fbp,    fullfile(output_dir, 'studycomp_wcwm_oasis_fbp_ci_table.csv'));

writetable(boot_tsila_wcwm_w_pib,  fullfile(output_dir, 'studycomp_wcwm_wisc_pib_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_w_pib,   fullfile(output_dir, 'studycomp_wcwm_wisc_pib_boot_tdrs.csv'));
writetable(ci_table_wcwm_w_pib,    fullfile(output_dir, 'studycomp_wcwm_wisc_pib_ci_table.csv'));

% STUDY
writetable(boot_tsila_study_a_fbp,  fullfile(output_dir, 'studycomp_study_adni_fbp_boot_tsila.csv'));
writetable(boot_tdrs_study_a_fbp,   fullfile(output_dir, 'studycomp_study_adni_fbp_boot_tdrs.csv'));
writetable(ci_table_study_a_fbp,    fullfile(output_dir, 'studycomp_study_adni_fbp_ci_table.csv'));

writetable(boot_tsila_study_a_fbb,  fullfile(output_dir, 'studycomp_study_adni_fbb_boot_tsila.csv'));
writetable(boot_tdrs_study_a_fbb,   fullfile(output_dir, 'studycomp_study_adni_fbb_boot_tdrs.csv'));
writetable(ci_table_study_a_fbb,    fullfile(output_dir, 'studycomp_study_adni_fbb_ci_table.csv'));

writetable(boot_tsila_study_o_pib,  fullfile(output_dir, 'studycomp_study_oasis_pib_boot_tsila.csv'));
writetable(boot_tdrs_study_o_pib,   fullfile(output_dir, 'studycomp_study_oasis_pib_boot_tdrs.csv'));
writetable(ci_table_study_o_pib,    fullfile(output_dir, 'studycomp_study_oasis_pib_ci_table.csv'));

writetable(boot_tsila_study_o_fbp,  fullfile(output_dir, 'studycomp_study_oasis_fbp_boot_tsila.csv'));
writetable(boot_tdrs_study_o_fbp,   fullfile(output_dir, 'studycomp_study_oasis_fbp_boot_tdrs.csv'));
writetable(ci_table_study_o_fbp,    fullfile(output_dir, 'studycomp_study_oasis_fbp_ci_table.csv'));

writetable(boot_tsila_study_w_pib,  fullfile(output_dir, 'studycomp_study_wisc_pib_boot_tsila.csv'));
writetable(boot_tdrs_study_w_pib,   fullfile(output_dir, 'studycomp_study_wisc_pib_boot_tdrs.csv'));
writetable(ci_table_study_w_pib,    fullfile(output_dir, 'studycomp_study_wisc_pib_ci_table.csv'));



