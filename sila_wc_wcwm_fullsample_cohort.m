function sila_wc_wcwm_fullsample_cohort()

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

wc_adni = wc(strcmp(wc.cohort, 'ADNI'), :);
wc_oasis = wc(strcmp(wc.cohort, 'OASIS'), :);
wc_wisc = wc(strcmp(wc.cohort, 'WISC'), :);
%wc_mcsa = wc(strcmp(wc.cohort, 'MCSA'), :);
%wc_nomcsa = wc(~strcmp(wc.cohort, 'MCSA'), :);
wc_noaadni = wc(~strcmp(wc.cohort, 'ADNI'), :);

wcwm_adni = wcwm(strcmp(wcwm.cohort, 'ADNI'), :);
wcwm_oasis = wcwm(strcmp(wcwm.cohort, 'OASIS'), :);
wcwm_wisc = wcwm(strcmp(wcwm.cohort, 'WISC'), :);
% wcwm_mcsa = wcwm(strcmp(wcwm.cohort, 'MCSA'), :);
% wcwm_nomcsa = wcwm(~strcmp(wc.cohort, 'MCSA'), :);
wcwm_noadni = wcwm(~strcmp(wcwm.cohort, 'ADNI'), :);

cp = 20;

[tsila_wc_a,tdrs_wc_a] = SILA(wc_adni.age,wc_adni.val,wc_adni.subid,0.25,cp,200);
test_wc_a = SILA_estimate(tsila_wc_a,wc_adni.age,wc_adni.val,wc_adni.subid,'truncate_aget0','no');
[tsila_wc_o,tdrs_wc_o] = SILA(wc_oasis.age,wc_oasis.val,wc_oasis.subid,0.25,cp,200);
test_wc_o = SILA_estimate(tsila_wc_o,wc_oasis.age,wc_oasis.val,wc_oasis.subid,'truncate_aget0','no');
[tsila_wc_w,tdrs_wc_w] = SILA(wc_wisc.age,wc_wisc.val,wc_wisc.subid,0.25,cp,200);
test_wc_w = SILA_estimate(tsila_wc_w,wc_wisc.age,wc_wisc.val,wc_wisc.subid,'truncate_aget0','no');
% [tsila_wc_m,tdrs_wc_m] = SILA(wc_mcsa.age,wc_mcsa.val,wc_mcsa.subid,0.25,cp,200);
% test_wc_m = SILA_estimate(tsila_wc_m,wc_mcsa.age,wc_mcsa.val,wc_mcsa.subid,'truncate_aget0','no');
% [tsila_wc_nm,tdrs_wc_nm] = SILA(wc_nomcsa.age,wc_nomcsa.val,wc_nomcsa.subid,0.25,cp,200);
% test_wc_nm = SILA_estimate(tsila_wc_nm,wc_nomcsa.age,wc_nomcsa.val,wc_nomcsa.subid,'truncate_aget0','no');
[tsila_wc_na,tdrs_wc_na] = SILA(wc_noaadni.age,wc_noaadni.val,wc_noaadni.subid,0.25,cp,200);
test_wc_na = SILA_estimate(tsila_wc_na,wc_noaadni.age,wc_noaadni.val,wc_noaadni.subid,'truncate_aget0','no');


[tsila_wcwm_a,tdrs_wcwm_a] = SILA(wcwm_adni.age,wcwm_adni.val,wcwm_adni.subid,0.25,cp,200);
test_wcwm_a = SILA_estimate(tsila_wcwm_a,wcwm_adni.age,wcwm_adni.val,wcwm_adni.subid,'truncate_aget0','no');
[tsila_wcwm_o,tdrs_wcwm_o] = SILA(wcwm_oasis.age,wcwm_oasis.val,wcwm_oasis.subid,0.25,cp,200);
test_wcwm_o = SILA_estimate(tsila_wcwm_o,wcwm_oasis.age,wcwm_oasis.val,wcwm_oasis.subid,'truncate_aget0','no');
[tsila_wcwm_w,tdrs_wcwm_w] = SILA(wcwm_wisc.age,wcwm_wisc.val,wcwm_wisc.subid,0.25,cp,200);
test_wcwm_w = SILA_estimate(tsila_wcwm_w,wcwm_wisc.age,wcwm_wisc.val,wcwm_wisc.subid,'truncate_aget0','no');
% [tsila_wcwm_m,tdrs_wcwm_m] = SILA(wcwm_mcsa.age,wcwm_mcsa.val,wcwm_mcsa.subid,0.25,cp,200);
% test_wcwm_m = SILA_estimate(tsila_wcwm_m,wcwm_mcsa.age,wcwm_mcsa.val,wcwm_mcsa.subid,'truncate_aget0','no');
% [tsila_wcwm_nm,tdrs_wcwm_nm] = SILA(wcwm_nomcsa.age,wcwm_nomcsa.val,wcwm_nomcsa.subid,0.25,cp,200);
% test_wcwm_nm = SILA_estimate(tsila_wcwm_nm,wcwm_nomcsa.age,wcwm_nomcsa.val,wcwm_nomcsa.subid,'truncate_aget0','no');
[tsila_wcwm_na,tdrs_wcwm_na] = SILA(wcwm_noadni.age,wcwm_noadni.val,wcwm_noadni.subid,0.25,cp,200);
test_wcwm_na = SILA_estimate(tsila_wcwm_na,wcwm_noadni.age,wcwm_noadni.val,wcwm_noadni.subid,'truncate_aget0','no');


% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(tsila_wc_a,  fullfile(output_dir, 'wc_adni_full_tsila.csv'));
writetable(tdrs_wc_a,   fullfile(output_dir, 'wc_adni_full_tdrs.csv'));
writetable(test_wc_a, fullfile(output_dir, 'wc_adni_full_onsets.csv'));

writetable(tsila_wc_o,  fullfile(output_dir, 'wc_oasis_full_tsila.csv'));
writetable(tdrs_wc_o,   fullfile(output_dir, 'wc_oasis_full_tdrs.csv'));
writetable(test_wc_o, fullfile(output_dir, 'wc_oasis_full_onsets.csv'));

writetable(tsila_wc_w,  fullfile(output_dir, 'wc_wisc_full_tsila.csv'));
writetable(tdrs_wc_w,   fullfile(output_dir, 'wc_wisc_full_tdrs.csv'));
writetable(test_wc_w, fullfile(output_dir, 'wc_wisc_full_onsets.csv'));

% writetable(tsila_wc_m,  fullfile(output_dir, 'wc_mcsa_full_tsila.csv'));
% writetable(tdrs_wc_m,   fullfile(output_dir, 'wc_mcsa_full_tdrs.csv'));
% writetable(test_wc_m, fullfile(output_dir, 'wc_mcsa_full_onsets.csv'));
% 
% writetable(tsila_wc_nm,  fullfile(output_dir, 'wc_nomcsa_full_tsila.csv'));
% writetable(tdrs_wc_nm,   fullfile(output_dir, 'wc_nomcsa_full_tdrs.csv'));
% writetable(test_wc_nm, fullfile(output_dir, 'wc_nomcsa_full_onsets.csv'));

writetable(tsila_wc_na,  fullfile(output_dir, 'wc_noadni_full_tsila.csv'));
writetable(tdrs_wc_na,   fullfile(output_dir, 'wc_noadni_full_tdrs.csv'));
writetable(test_wc_na, fullfile(output_dir, 'wc_noadni_full_onsets.csv'));

% WCWM
writetable(tsila_wcwm_a,  fullfile(output_dir, 'wcwm_adni_full_tsila.csv'));
writetable(tdrs_wcwm_a,   fullfile(output_dir, 'wcwm_adni_full_tdrs.csv'));
writetable(test_wcwm_a, fullfile(output_dir, 'wcwm_adni_full_onsets.csv'));

writetable(tsila_wcwm_o,  fullfile(output_dir, 'wcwm_oasis_full_tsila.csv'));
writetable(tdrs_wcwm_o,   fullfile(output_dir, 'wcwm_oasis_full_tdrs.csv'));
writetable(test_wcwm_o, fullfile(output_dir, 'wcwm_oasis_full_onsets.csv'));

writetable(tsila_wcwm_w,  fullfile(output_dir, 'wcwm_wisc_full_tsila.csv'));
writetable(tdrs_wcwm_w,   fullfile(output_dir, 'wcwm_wisc_full_tdrs.csv'));
writetable(test_wcwm_w, fullfile(output_dir, 'wcwm_wisc_full_onsets.csv'));

% writetable(tsila_wcwm_m,  fullfile(output_dir, 'wcwm_mcsa_full_tsila.csv'));
% writetable(tdrs_wcwm_m,   fullfile(output_dir, 'wcwm_mcsa_full_tdrs.csv'));
% writetable(test_wcwm_m, fullfile(output_dir, 'wcwm_mcsa_full_onsets.csv'));
% 
% writetable(tsila_wcwm_nm,  fullfile(output_dir, 'wcwm_nomcsa_full_tsila.csv'));
% writetable(tdrs_wcwm_nm,   fullfile(output_dir, 'wcwm_nomcsa_full_tdrs.csv'));
% writetable(test_wcwm_nm, fullfile(output_dir, 'wcwm_nomcsa_full_onsets.csv'));

writetable(tsila_wcwm_na,  fullfile(output_dir, 'wcwm_noadni_full_tsila.csv'));
writetable(tdrs_wcwm_na,   fullfile(output_dir, 'wcwm_noadni_full_tdrs.csv'));
writetable(test_wcwm_na, fullfile(output_dir, 'wcwm_noadni_full_onsets.csv'));
