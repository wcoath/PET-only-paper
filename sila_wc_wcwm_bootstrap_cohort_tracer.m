function sila_wc_wcwm_bootstrap_cohort_tracer()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_nomcsa.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');

wc   = t(strcmp(t.proc, 'WC'),   :);
wcwm   = t(strcmp(t.proc, 'WCWM'),   :);

wc_adni_fbp = wc(strcmp(wc.cohort, 'ADNI') & strcmp(wc.tracer, 'FBP'), :);
wc_adni_fbb = wc(strcmp(wc.cohort, 'ADNI') & strcmp(wc.tracer, 'FBB'), :);
wc_oasis_pib = wc(strcmp(wc.cohort, 'OASIS') & strcmp(wc.tracer, 'PiB'), :);
wc_oasis_fbp = wc(strcmp(wc.cohort, 'OASIS') & strcmp(wc.tracer, 'FBP'), :);
wc_wisc_pib = wc(strcmp(wc.cohort, 'WISC') & strcmp(wc.tracer, 'PiB'), :);
% wc_mcsa_pib = wc(strcmp(wc.cohort, 'MCSA') & strcmp(wc.tracer, 'PiB'), :);

wcwm_adni_fbp = wcwm(strcmp(wcwm.cohort, 'ADNI') & strcmp(wcwm.tracer, 'FBP'), :);
wcwm_adni_fbb = wcwm(strcmp(wcwm.cohort, 'ADNI') & strcmp(wcwm.tracer, 'FBB'), :);
wcwm_oasis_pib = wcwm(strcmp(wcwm.cohort, 'OASIS') & strcmp(wcwm.tracer, 'PiB'), :);
wcwm_oasis_fbp = wcwm(strcmp(wcwm.cohort, 'OASIS') & strcmp(wcwm.tracer, 'FBP'), :);
wcwm_wisc_pib = wcwm(strcmp(wcwm.cohort, 'WISC') & strcmp(wcwm.tracer, 'PiB'), :);
% wcwm_mcsa_pib = wcwm(strcmp(wcwm.cohort, 'MCSA') & strcmp(wcwm.tracer, 'PiB'), :);

cp = 20;
b = 20;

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
% [boot_tsila_wc_m_pib, boot_tdrs_wc_m_pib, boot_onsets_wc_m_pib, boot_data_wc_m_pib, ci_table_wc_m_pib] = SILA_hybrid_bootstrap( ...
%     wc_mcsa_pib.age, wc_mcsa_pib.val, wc_mcsa_pib.subid, 0.25, cp, 200, b, 'truncate_aget0','no');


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
% [boot_tsila_wcwm_m_pib, boot_tdrs_wcwm_m_pib, boot_onsets_wcwm_m_pib, boot_data_wcwm_m_pib, ci_table_wcwm_m_pib] = SILA_hybrid_bootstrap( ...
%     wcwm_mcsa_pib.age, wcwm_mcsa_pib.val, wcwm_mcsa_pib.subid, 0.25, cp, 200, b, 'truncate_aget0','no');

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(boot_tsila_wc_a_fbp,  fullfile(output_dir, 'wc_adni_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_a_fbp,   fullfile(output_dir, 'wc_adni_fbp_boot_tdrs.csv'));
writetable(ci_table_wc_a_fbp,    fullfile(output_dir, 'wc_adni_fbp_ci_table.csv'));

writetable(boot_tsila_wc_a_fbb,  fullfile(output_dir, 'wc_adni_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wc_a_fbb,   fullfile(output_dir, 'wc_adni_fbb_boot_tdrs.csv'));
writetable(ci_table_wc_a_fbb,    fullfile(output_dir, 'wc_adni_fbb_ci_table.csv'));

writetable(boot_tsila_wc_o_pib,  fullfile(output_dir, 'wc_oasis_pib_boot_tsila.csv'));
writetable(boot_tdrs_wc_o_pib,   fullfile(output_dir, 'wc_oasis_pib_boot_tdrs.csv'));
writetable(ci_table_wc_o_pib,    fullfile(output_dir, 'wc_oasis_pib_ci_table.csv'));

writetable(boot_tsila_wc_o_fbp,  fullfile(output_dir, 'wc_oasis_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_o_fbp,   fullfile(output_dir, 'wc_oasis_fbp_boot_tdrs.csv'));
writetable(ci_table_wc_o_fbp,    fullfile(output_dir, 'wc_oasis_fbp_ci_table.csv'));

writetable(boot_tsila_wc_w_pib,  fullfile(output_dir, 'wc_wisc_pib_boot_tsila.csv'));
writetable(boot_tdrs_wc_w_pib,   fullfile(output_dir, 'wc_wisc_pib_boot_tdrs.csv'));
writetable(ci_table_wc_w_pib,    fullfile(output_dir, 'wc_wisc_pib_ci_table.csv'));

% writetable(boot_tsila_wc_m_pib,  fullfile(output_dir, 'wc_mcsa_pib_boot_tsila.csv'));
% writetable(boot_tdrs_wc_m_pib,   fullfile(output_dir, 'wc_mcsa_pib_boot_tdrs.csv'));
% writetable(boot_onsets_wc_m_pib, fullfile(output_dir, 'wc_mcsa_pib_boot_onsets.csv'));
% writetable(boot_data_wc_m_pib,   fullfile(output_dir, 'wc_mcsa_pib_boot_data.csv'));
% writetable(ci_table_wc_m_pib,    fullfile(output_dir, 'wc_mcsa_pib_ci_table.csv'));

% WCWM
writetable(boot_tsila_wcwm_a_fbp,  fullfile(output_dir, 'wcwm_adni_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_a_fbp,   fullfile(output_dir, 'wcwm_adni_fbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_a_fbp,    fullfile(output_dir, 'wcwm_adni_fbp_ci_table.csv'));

writetable(boot_tsila_wcwm_a_fbb,  fullfile(output_dir, 'wcwm_adni_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_a_fbb,   fullfile(output_dir, 'wcwm_adni_fbb_boot_tdrs.csv'));
writetable(ci_table_wcwm_a_fbb,    fullfile(output_dir, 'wcwm_adni_fbb_ci_table.csv'));

writetable(boot_tsila_wcwm_o_pib,  fullfile(output_dir, 'wcwm_oasis_pib_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_o_pib,   fullfile(output_dir, 'wcwm_oasis_pib_boot_tdrs.csv'));
writetable(ci_table_wcwm_o_pib,    fullfile(output_dir, 'wcwm_oasis_pib_ci_table.csv'));

writetable(boot_tsila_wcwm_o_fbp,  fullfile(output_dir, 'wcwm_oasis_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_o_fbp,   fullfile(output_dir, 'wcwm_oasis_fbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_o_fbp,    fullfile(output_dir, 'wcwm_oasis_fbp_ci_table.csv'));

writetable(boot_tsila_wcwm_w_pib,  fullfile(output_dir, 'wcwm_wisc_pib_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_w_pib,   fullfile(output_dir, 'wcwm_wisc_pib_boot_tdrs.csv'));
writetable(ci_table_wcwm_w_pib,    fullfile(output_dir, 'wcwm_wisc_pib_ci_table.csv'));
% 
% writetable(boot_tsila_wcwm_m_pib,  fullfile(output_dir, 'wcwm_mcsa_pib_boot_tsila.csv'));
% writetable(boot_tdrs_wcwm_m_pib,   fullfile(output_dir, 'wcwm_mcsa_pib_boot_tdrs.csv'));
% writetable(boot_onsets_wcwm_m_pib, fullfile(output_dir, 'wcwm_mcsa_pib_boot_onsets.csv'));
% writetable(boot_data_wcwm_m_pib,   fullfile(output_dir, 'wcwm_mcsa_pib_boot_data.csv'));
% writetable(ci_table_wcwm_m_pib,    fullfile(output_dir, 'wcwm_mcsa_pib_ci_table.csv'));
