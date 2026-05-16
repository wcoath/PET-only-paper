function sila_wc_wcwm_bootstrap_tracer()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_nomcsa.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','tracer','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');
wcwm   = t(strcmp(t.proc, 'WCWM'),   :);
wc   = t(strcmp(t.proc, 'WC'),   :);

wc_fbp = wc(strcmp(wc.tracer, 'FBP'), :);
wc_fbb = wc(strcmp(wc.tracer, 'FBB'), :);
wc_pib = wc(strcmp(wc.tracer, 'PiB'), :);
% wc_mcsa = wc(strcmp(wc.tracer, 'MCSA'), :);
% wc_nomcsa = wc(~strcmp(wc.tracer, 'MCSA'), :);
wc_nofbp = wc(~strcmp(wc.tracer, 'FBP'), :);
% 
wcwm_fbp = wcwm(strcmp(wcwm.tracer, 'FBP'), :);
wcwm_fbb = wcwm(strcmp(wcwm.tracer, 'FBB'), :);
wcwm_pib = wcwm(strcmp(wcwm.tracer, 'PiB'), :);
% wcwm_mcsa = wcwm(strcmp(wcwm.tracer, 'MCSA'), :);
% wcwm_nomcsa = wcwm(~strcmp(wcwm.tracer, 'MCSA'), :);
wcwm_nofbp = wcwm(~strcmp(wcwm.tracer, 'FBP'), :);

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
% [boot_tsila_wc_m, boot_tdrs_wc_m, boot_onsets_wc_m, boot_data_wc_m, ci_table_wc_m] = SILA_hybrid_bootstrap( ...
%     wc_mcsa.age, wc_mcsa.val, wc_mcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
% [boot_tsila_wc_nm, boot_tdrs_wc_nm, boot_onsets_wc_nm, boot_data_wc_nm, ci_table_wc_nm] = SILA_hybrid_bootstrap( ...
%     wc_nomcsa.age, wc_nomcsa.val, wc_nomcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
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
% [boot_tsila_wcwm_m, boot_tdrs_wcwm_m, boot_onsets_wcwm_m, boot_data_wcwm_m, ci_table_wcwm_m] = SILA_hybrid_bootstrap( ...
%     wcwm_mcsa.age, wcwm_mcsa.val, wcwm_mcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
% [boot_tsila_wcwm_nm, boot_tdrs_wcwm_nm, boot_onsets_wcwm_nm, boot_data_wcwm_nm, ci_table_wcwm_nm] = SILA_hybrid_bootstrap( ...
%     wcwm_nomcsa.age, wcwm_nomcsa.val, wcwm_nomcsa.subid, 0.25, cp, 200, b, 'truncate_aget0','no');
[boot_tsila_wcwm_nofbp, boot_tdrs_wcwm_nofbp, ~ , ~ , ci_table_wcwm_nofbp, ~] = SILA_GMM_hybrid_bootstrap_light( ...
    wcwm_nofbp.age, wcwm_nofbp.val, wcwm_nofbp.subid, 0.25, cp, 200, b, ...
    'use_gmm', false, 'truncate_aget0','no', ...
    'save_boot_data', false, 'save_boot_onsets', false);

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';


% WC
writetable(boot_tsila_wc_fbp,  fullfile(output_dir, 'wc_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_fbp,   fullfile(output_dir, 'wc_fbp_boot_tdrs.csv'));
writetable(ci_table_wc_fbp,    fullfile(output_dir, 'wc_fbp_ci_table.csv'));

writetable(boot_tsila_wc_fbb,  fullfile(output_dir, 'wc_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wc_fbb,   fullfile(output_dir, 'wc_fbb_boot_tdrs.csv'));
writetable(ci_table_wc_fbb,    fullfile(output_dir, 'wc_fbb_ci_table.csv'));

writetable(boot_tsila_wc_pib,  fullfile(output_dir, 'wc_pib_boot_tsila.csv'));
writetable(boot_tdrs_wc_pib,   fullfile(output_dir, 'wc_pib_boot_tdrs.csv'));
writetable(ci_table_wc_pib,    fullfile(output_dir, 'wc_pib_ci_table.csv'));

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

writetable(boot_tsila_wc_nofbp,  fullfile(output_dir, 'wc_nofbp_boot_tsila.csv'));
writetable(boot_tdrs_wc_nofbp,   fullfile(output_dir, 'wc_nofbp_boot_tdrs.csv'));
writetable(ci_table_wc_nofbp,    fullfile(output_dir, 'wc_nofbp_ci_table.csv'));

% WCWM
writetable(boot_tsila_wcwm_fbp,  fullfile(output_dir, 'wcwm_fbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_fbp,   fullfile(output_dir, 'wcwm_fbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_fbp,    fullfile(output_dir, 'wcwm_fbp_ci_table.csv'));

writetable(boot_tsila_wcwm_fbb,  fullfile(output_dir, 'wcwm_fbb_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_fbb,   fullfile(output_dir, 'wcwm_fbb_boot_tdrs.csv'));
writetable(ci_table_wcwm_fbb,    fullfile(output_dir, 'wcwm_fbb_ci_table.csv'));

writetable(boot_tsila_wcwm_pib,  fullfile(output_dir, 'wcwm_pib_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_pib,   fullfile(output_dir, 'wcwm_pib_boot_tdrs.csv'));
writetable(ci_table_wcwm_pib,    fullfile(output_dir, 'wcwm_pib_ci_table.csv'));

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

writetable(boot_tsila_wcwm_nofbp,  fullfile(output_dir, 'wcwm_nofbp_boot_tsila.csv'));
writetable(boot_tdrs_wcwm_nofbp,   fullfile(output_dir, 'wcwm_nofbp_boot_tdrs.csv'));
writetable(ci_table_wcwm_nofbp,    fullfile(output_dir, 'wcwm_nofbp_ci_table.csv'));
