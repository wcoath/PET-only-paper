function sila_wc_wcwm_fullsample_pooled()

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
% wc_nomcsa = wc(~strcmp(wc.cohort, 'MCSA'), :);
% wcwm_nomcsa = wcwm(~strcmp(wcwm.cohort, 'MCSA'), :);
cp = 20;

[tsila_wc,tdrs_wc] = SILA(wc.age,wc.val,wc.subid,0.25,cp,200);
test_wc = SILA_estimate(tsila_wc,wc.age,wc.val,wc.subid,'truncate_aget0','no');

[tsila_wcwm,tdrs_wcwm] = SILA(wcwm.age,wcwm.val,wcwm.subid,0.25,cp,200);
test_wcwm = SILA_estimate(tsila_wcwm,wcwm.age,wcwm.val,wcwm.subid,'truncate_aget0','no');

% [tsila_wc_nm,tdrs_wc_nm] = SILA(wc_nomcsa.age,wc_nomcsa.val,wc_nomcsa.subid,0.25,cp,200);
% test_wc_nm = SILA_estimate(tsila_wc_nm,wc_nomcsa.age,wc_nomcsa.val,wc_nomcsa.subid,'truncate_aget0','no');
% 
% [tsila_wcwm_nm,tdrs_wcwm_nm] = SILA(wcwm_nomcsa.age,wcwm_nomcsa.val,wcwm_nomcsa.subid,0.25,cp,200);
% test_wcwm_nm = SILA_estimate(tsila_wcwm_nm,wcwm_nomcsa.age,wcwm_nomcsa.val,wcwm_nomcsa.subid,'truncate_aget0','no');

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(tsila_wc,  fullfile(output_dir, 'wc_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wc,   fullfile(output_dir, 'wc_fulldata_pooled_full_tdrs.csv'));
writetable(test_wc, fullfile(output_dir, 'wc_fulldata_pooled_full_onsets.csv'));


% WCWM
writetable(tsila_wcwm,  fullfile(output_dir, 'wcwm_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wcwm,   fullfile(output_dir, 'wcwm_fulldata_pooled_full_tdrs.csv'));
writetable(test_wcwm, fullfile(output_dir, 'wcwm_fulldata_pooled_full_onsets.csv'));

% WC no MCSA
% writetable(tsila_wc_nm,  fullfile(output_dir, 'wc_fulldata_poolednomcsa_full_tsila.csv'));
% writetable(tdrs_wc_nm,   fullfile(output_dir, 'wc_fulldata_poolednomcsa_full_tdrs.csv'));
% writetable(test_wc_nm, fullfile(output_dir, 'wc_fulldata_poolednomcsa_full_onsets.csv'));
% 
% 
% % WCWM no MCSA
% writetable(tsila_wcwm_nm,  fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_full_tsila.csv'));
% writetable(tdrs_wcwm_nm,   fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_full_tdrs.csv'));
% writetable(test_wcwm_nm, fullfile(output_dir, 'wcwm_fulldata_poolednomcsa_full_onsets.csv'));

