function sila_studycomp_fullsample_pooled_apoe_sex()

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

cp = 20;

[tsila_wc_f,tdrs_wc_f] = SILA(wc_f.age,wc_f.val,wc_f.subid,0.25,cp,200);
test_wc_f = SILA_estimate(tsila_wc_f,wc_f.age,wc_f.val,wc_f.subid,'truncate_aget0','no');

[tsila_wc_m,tdrs_wc_m] = SILA(wc_m.age,wc_m.val,wc_m.subid,0.25,cp,200);
test_wc_m = SILA_estimate(tsila_wc_m,wc_m.age,wc_m.val,wc_m.subid,'truncate_aget0','no');

[tsila_wc_c,tdrs_wc_c] = SILA(wc_c.age,wc_c.val,wc_c.subid,0.25,cp,200);
test_wc_c = SILA_estimate(tsila_wc_c,wc_c.age,wc_c.val,wc_c.subid,'truncate_aget0','no');

[tsila_wc_nc,tdrs_wc_nc] = SILA(wc_nc.age,wc_nc.val,wc_nc.subid,0.25,cp,200);
test_wc_nc = SILA_estimate(tsila_wc_nc,wc_nc.age,wc_nc.val,wc_nc.subid,'truncate_aget0','no');

[tsila_wcwm_f,tdrs_wcwm_f] = SILA(wcwm_f.age,wcwm_f.val,wcwm_f.subid,0.25,cp,200);
test_wcwm_f = SILA_estimate(tsila_wcwm_f,wcwm_f.age,wcwm_f.val,wcwm_f.subid,'truncate_aget0','no');

[tsila_wcwm_m,tdrs_wcwm_m] = SILA(wcwm_m.age,wcwm_m.val,wcwm_m.subid,0.25,cp,200);
test_wcwm_m = SILA_estimate(tsila_wcwm_m,wcwm_m.age,wcwm_m.val,wcwm_m.subid,'truncate_aget0','no');

[tsila_wcwm_c,tdrs_wcwm_c] = SILA(wcwm_c.age,wcwm_c.val,wcwm_c.subid,0.25,cp,200);
test_wcwm_c = SILA_estimate(tsila_wcwm_c,wcwm_c.age,wcwm_c.val,wcwm_c.subid,'truncate_aget0','no');

[tsila_wcwm_nc,tdrs_wcwm_nc] = SILA(wcwm_nc.age,wcwm_nc.val,wcwm_nc.subid,0.25,cp,200);
test_wcwm_nc = SILA_estimate(tsila_wcwm_nc,wcwm_nc.age,wcwm_nc.val,wcwm_nc.subid,'truncate_aget0','no');

[tsila_study_f,tdrs_study_f] = SILA(study_f.age,study_f.val,study_f.subid,0.25,cp,200);
test_study_f = SILA_estimate(tsila_study_f,study_f.age,study_f.val,study_f.subid,'truncate_aget0','no');

[tsila_study_m,tdrs_study_m] = SILA(study_m.age,study_m.val,study_m.subid,0.25,cp,200);
test_study_m = SILA_estimate(tsila_study_m,study_m.age,study_m.val,study_m.subid,'truncate_aget0','no');

[tsila_study_c,tdrs_study_c] = SILA(study_c.age,study_c.val,study_c.subid,0.25,cp,200);
test_study_c = SILA_estimate(tsila_study_c,study_c.age,study_c.val,study_c.subid,'truncate_aget0','no');

[tsila_study_nc,tdrs_study_nc] = SILA(study_nc.age,study_nc.val,study_nc.subid,0.25,cp,200);
test_study_nc = SILA_estimate(tsila_study_nc,study_nc.age,study_nc.val,study_nc.subid,'truncate_aget0','no');

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(tsila_wc_f,  fullfile(output_dir, 'female_studycomp_wc_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wc_f,   fullfile(output_dir, 'female_studycomp_wc_fulldata_pooled_full_tdrs.csv'));
writetable(test_wc_f, fullfile(output_dir, 'female_studycomp_wc_fulldata_pooled_full_onsets.csv'));

writetable(tsila_wc_m,  fullfile(output_dir, 'male_studycomp_wc_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wc_m,   fullfile(output_dir, 'male_studycomp_wc_fulldata_pooled_full_tdrs.csv'));
writetable(test_wc_m, fullfile(output_dir, 'male_studycomp_wc_fulldata_pooled_full_onsets.csv'));

writetable(tsila_wc_c,  fullfile(output_dir, 'carrier_studycomp_wc_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wc_c,   fullfile(output_dir, 'carrier_studycomp_wc_fulldata_pooled_full_tdrs.csv'));
writetable(test_wc_c, fullfile(output_dir, 'carrier_studycomp_wc_fulldata_pooled_full_onsets.csv'));

writetable(tsila_wc_nc,  fullfile(output_dir, 'noncarrier_studycomp_wc_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wc_nc,   fullfile(output_dir, 'noncarrier_studycomp_wc_fulldata_pooled_full_tdrs.csv'));
writetable(test_wc_nc, fullfile(output_dir, 'noncarrier_studycomp_wc_fulldata_pooled_full_onsets.csv'));

% WCWM
writetable(tsila_wcwm_f,  fullfile(output_dir, 'female_studycomp_wcwm_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wcwm_f,   fullfile(output_dir, 'female_studycomp_wcwm_fulldata_pooled_full_tdrs.csv'));
writetable(test_wcwm_f, fullfile(output_dir, 'female_studycomp_wcwm_fulldata_pooled_full_onsets.csv'));

writetable(tsila_wcwm_m,  fullfile(output_dir, 'male_studycomp_wcwm_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wcwm_m,   fullfile(output_dir, 'male_studycomp_wcwm_fulldata_pooled_full_tdrs.csv'));
writetable(test_wcwm_m, fullfile(output_dir, 'male_studycomp_wcwm_fulldata_pooled_full_onsets.csv'));

writetable(tsila_wcwm_c,  fullfile(output_dir, 'carrier_studycomp_wcwm_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wcwm_c,   fullfile(output_dir, 'carrier_studycomp_wcwm_fulldata_pooled_full_tdrs.csv'));
writetable(test_wcwm_c, fullfile(output_dir, 'carrier_studycomp_wcwm_fulldata_pooled_full_onsets.csv'));

writetable(tsila_wcwm_nc,  fullfile(output_dir, 'noncarrier_studycomp_wcwm_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wcwm_nc,   fullfile(output_dir, 'noncarrier_studycomp_wcwm_fulldata_pooled_full_tdrs.csv'));
writetable(test_wcwm_nc, fullfile(output_dir, 'noncarrier_studycomp_wcwm_fulldata_pooled_full_onsets.csv'));

% STUDY
writetable(tsila_study_f,  fullfile(output_dir, 'female_studycomp_study_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_study_f,   fullfile(output_dir, 'female_studycomp_study_fulldata_pooled_full_tdrs.csv'));
writetable(test_study_f, fullfile(output_dir, 'female_studycomp_study_fulldata_pooled_full_onsets.csv'));

writetable(tsila_study_m,  fullfile(output_dir, 'male_studycomp_study_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_study_m,   fullfile(output_dir, 'male_studycomp_study_fulldata_pooled_full_tdrs.csv'));
writetable(test_study_m, fullfile(output_dir, 'male_studycomp_study_fulldata_pooled_full_onsets.csv'));

writetable(tsila_study_c,  fullfile(output_dir, 'carrier_studycomp_study_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_study_c,   fullfile(output_dir, 'carrier_studycomp_study_fulldata_pooled_full_tdrs.csv'));
writetable(test_study_c, fullfile(output_dir, 'carrier_studycomp_study_fulldata_pooled_full_onsets.csv'));

writetable(tsila_study_nc,  fullfile(output_dir, 'noncarrier_studycomp_study_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_study_nc,   fullfile(output_dir, 'noncarrier_studycomp_study_fulldata_pooled_full_tdrs.csv'));
writetable(test_study_nc, fullfile(output_dir, 'noncarrier_studycomp_study_fulldata_pooled_full_onsets.csv'));

