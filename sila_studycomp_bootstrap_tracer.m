function sila_studycomp_bootstrap_tracer()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','tracer','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');
wcwm   = t(strcmp(t.proc, 'WCWM'),   :);
wc   = t(strcmp(t.proc, 'WC'),   :);
study   = t(strcmp(t.proc, 'SITE'),   :);

wc_fbp = wc(strcmp(wc.tracer, 'FBP'), :);
wc_fbb = wc(strcmp(wc.tracer, 'FBB'), :);
wc_pib = wc(strcmp(wc.tracer, 'PiB'), :);
wc_nofbp = wc(~strcmp(wc.tracer, 'FBP'), :);

wcwm_fbp = wcwm(strcmp(wcwm.tracer, 'FBP'), :);
wcwm_fbb = wcwm(strcmp(wcwm.tracer, 'FBB'), :);
wcwm_pib = wcwm(strcmp(wcwm.tracer, 'PiB'), :);
wcwm_nofbp = wcwm(~strcmp(wcwm.tracer, 'FBP'), :);

study_fbp = study(strcmp(study.tracer, 'FBP'), :);
study_fbb = study(strcmp(study.tracer, 'FBB'), :);
study_pib = study(strcmp(study.tracer, 'PiB'), :);
study_nofbp = study(~strcmp(study.tracer, 'FBP'), :);

cp = 20;
b = 1000;


[boot_tsila_wc_fbp, boot_tdrs_wc_fbp, ~ , ~ , ci_table_wc_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_fbp.age, wc_fbp.val, wc_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_fbb, boot_tdrs_wc_fbb, ~ , ~ , ci_table_wc_fbb, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_fbb.age, wc_fbb.val, wc_fbb.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_pib, boot_tdrs_wc_pib, ~ , ~ , ci_table_wc_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_pib.age, wc_pib.val, wc_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wc_nofbp, boot_tdrs_wc_nofbp, ~ , ~ , ci_table_wc_nofbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wc_nofbp.age, wc_nofbp.val, wc_nofbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_wcwm_fbp, boot_tdrs_wcwm_fbp, ~ , ~ , ci_table_wcwm_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_fbp.age, wcwm_fbp.val, wcwm_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_fbb, boot_tdrs_wcwm_fbb, ~ , ~ , ci_table_wcwm_fbb, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_fbb.age, wcwm_fbb.val, wcwm_fbb.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_pib, boot_tdrs_wcwm_pib, ~ , ~ , ci_table_wcwm_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_pib.age, wcwm_pib.val, wcwm_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_wcwm_nofbp, boot_tdrs_wcwm_nofbp, ~ , ~ , ci_table_wcwm_nofbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_nofbp.age, wcwm_nofbp.val, wcwm_nofbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

[boot_tsila_study_fbp, boot_tdrs_study_fbp, ~ , ~ , ci_table_study_fbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_fbp.age, study_fbp.val, study_fbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_fbb, boot_tdrs_study_fbb, ~ , ~ , ci_table_study_fbb, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_fbb.age, study_fbb.val, study_fbb.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_pib, boot_tdrs_study_pib, ~ , ~ , ci_table_study_pib, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_pib.age, study_pib.val, study_pib.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);
[boot_tsila_study_nofbp, boot_tdrs_study_nofbp, ~ , ~ , ci_table_study_nofbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    study_nofbp.age, study_nofbp.val, study_nofbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(boot_tsila_wc_fbp,  fullfile(output_dir, 'studycomp_wc_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_fbp,   fullfile(output_dir, 'studycomp_wc_fbp_boot_tdrs.csv'));
writetable(ci_table_wc_fbp,    fullfile(output_dir, 'studycomp_wc_fbp_ci_table.csv'));

writetable(boot_tsila_wc_fbb,  fullfile(output_dir, 'studycomp_wc_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wc_fbb,   fullfile(output_dir, 'studycomp_wc_fbb_boot_tdrs.csv'));
writetable(ci_table_wc_fbb,    fullfile(output_dir, 'studycomp_wc_fbb_ci_table.csv'));

writetable(boot_tsila_wc_pib,  fullfile(output_dir, 'studycomp_wc_pib_boot_tsila.csv'));
writetable(boot_tdrs_wc_pib,   fullfile(output_dir, 'studycomp_wc_pib_boot_tdrs.csv'));
writetable(ci_table_wc_pib,    fullfile(output_dir, 'studycomp_wc_pib_ci_table.csv'));

writetable(boot_tsila_wc_nofbp,  fullfile(output_dir, 'studycomp_wc_nofbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_nofbp,   fullfile(output_dir, 'studycomp_wc_nofbp_boot_tdrs.csv'));
writetable(ci_table_wc_nofbp,    fullfile(output_dir, 'studycomp_wc_nofbp_ci_table.csv'));

% WCWM
writetable(boot_tsila_wcwm_fbp,  fullfile(output_dir, 'studycomp_wcwm_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_fbp,   fullfile(output_dir, 'studycomp_wcwm_fbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_fbp,    fullfile(output_dir, 'studycomp_wcwm_fbp_ci_table.csv'));

writetable(boot_tsila_wcwm_fbb,  fullfile(output_dir, 'studycomp_wcwm_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_fbb,   fullfile(output_dir, 'studycomp_wcwm_fbb_boot_tdrs.csv'));
writetable(ci_table_wcwm_fbb,    fullfile(output_dir, 'studycomp_wcwm_fbb_ci_table.csv'));

writetable(boot_tsila_wcwm_pib,  fullfile(output_dir, 'studycomp_wcwm_pib_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_pib,   fullfile(output_dir, 'studycomp_wcwm_pib_boot_tdrs.csv'));
writetable(ci_table_wcwm_pib,    fullfile(output_dir, 'studycomp_wcwm_pib_ci_table.csv'));

writetable(boot_tsila_wcwm_nofbp,  fullfile(output_dir, 'studycomp_wcwm_nofbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_nofbp,   fullfile(output_dir, 'studycomp_wcwm_nofbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_nofbp,    fullfile(output_dir, 'studycomp_wcwm_nofbp_ci_table.csv'));

% STUDY
writetable(boot_tsila_study_fbp,  fullfile(output_dir, 'studycomp_study_fbp_boot_tsila.csv'));
writetable(boot_tdrs_study_fbp,   fullfile(output_dir, 'studycomp_study_fbp_boot_tdrs.csv'));
writetable(ci_table_study_fbp,    fullfile(output_dir, 'studycomp_study_fbp_ci_table.csv'));

writetable(boot_tsila_study_fbb,  fullfile(output_dir, 'studycomp_study_fbb_boot_tsila.csv'));
writetable(boot_tdrs_study_fbb,   fullfile(output_dir, 'studycomp_study_fbb_boot_tdrs.csv'));
writetable(ci_table_study_fbb,    fullfile(output_dir, 'studycomp_study_fbb_ci_table.csv'));

writetable(boot_tsila_study_pib,  fullfile(output_dir, 'studycomp_study_pib_boot_tsila.csv'));
writetable(boot_tdrs_study_pib,   fullfile(output_dir, 'studycomp_study_pib_boot_tdrs.csv'));
writetable(ci_table_study_pib,    fullfile(output_dir, 'studycomp_study_pib_ci_table.csv'));

writetable(boot_tsila_study_nofbp,  fullfile(output_dir, 'studycomp_study_nofbp_boot_tsila.csv'));
writetable(boot_tdrs_study_nofbp,   fullfile(output_dir, 'studycomp_study_nofbp_boot_tdrs.csv'));
writetable(ci_table_study_nofbp,    fullfile(output_dir, 'studycomp_study_nofbp_ci_table.csv'));
