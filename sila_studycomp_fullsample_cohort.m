function sila_studycomp_fullsample_cohort()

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

wc_adni = wc(strcmp(wc.cohort, 'ADNI'), :);
wc_oasis = wc(strcmp(wc.cohort, 'OASIS'), :);
wc_wisc = wc(strcmp(wc.cohort, 'WISC'), :);
wc_noaadni = wc(~strcmp(wc.cohort, 'ADNI'), :);

wcwm_adni = wcwm(strcmp(wcwm.cohort, 'ADNI'), :);
wcwm_oasis = wcwm(strcmp(wcwm.cohort, 'OASIS'), :);
wcwm_wisc = wcwm(strcmp(wcwm.cohort, 'WISC'), :);
wcwm_noadni = wcwm(~strcmp(wcwm.cohort, 'ADNI'), :);

study_adni = study(strcmp(study.cohort, 'ADNI'), :);
study_oasis = study(strcmp(study.cohort, 'OASIS'), :);
study_wisc = study(strcmp(study.cohort, 'WISC'), :);
study_noadni = study(~strcmp(study.cohort, 'ADNI'), :);

cp = 20;

[tsila_wc_a,tdrs_wc_a] = SILA(wc_adni.age,wc_adni.val,wc_adni.subid,0.25,cp,200);
test_wc_a = SILA_estimate(tsila_wc_a,wc_adni.age,wc_adni.val,wc_adni.subid,'truncate_aget0','no');
[tsila_wc_o,tdrs_wc_o] = SILA(wc_oasis.age,wc_oasis.val,wc_oasis.subid,0.25,cp,200);
test_wc_o = SILA_estimate(tsila_wc_o,wc_oasis.age,wc_oasis.val,wc_oasis.subid,'truncate_aget0','no');
[tsila_wc_w,tdrs_wc_w] = SILA(wc_wisc.age,wc_wisc.val,wc_wisc.subid,0.25,cp,200);
test_wc_w = SILA_estimate(tsila_wc_w,wc_wisc.age,wc_wisc.val,wc_wisc.subid,'truncate_aget0','no');
[tsila_wc_na,tdrs_wc_na] = SILA(wc_noaadni.age,wc_noaadni.val,wc_noaadni.subid,0.25,cp,200);
test_wc_na = SILA_estimate(tsila_wc_na,wc_noaadni.age,wc_noaadni.val,wc_noaadni.subid,'truncate_aget0','no');


[tsila_wcwm_a,tdrs_wcwm_a] = SILA(wcwm_adni.age,wcwm_adni.val,wcwm_adni.subid,0.25,cp,200);
test_wcwm_a = SILA_estimate(tsila_wcwm_a,wcwm_adni.age,wcwm_adni.val,wcwm_adni.subid,'truncate_aget0','no');
[tsila_wcwm_o,tdrs_wcwm_o] = SILA(wcwm_oasis.age,wcwm_oasis.val,wcwm_oasis.subid,0.25,cp,200);
test_wcwm_o = SILA_estimate(tsila_wcwm_o,wcwm_oasis.age,wcwm_oasis.val,wcwm_oasis.subid,'truncate_aget0','no');
[tsila_wcwm_w,tdrs_wcwm_w] = SILA(wcwm_wisc.age,wcwm_wisc.val,wcwm_wisc.subid,0.25,cp,200);
test_wcwm_w = SILA_estimate(tsila_wcwm_w,wcwm_wisc.age,wcwm_wisc.val,wcwm_wisc.subid,'truncate_aget0','no');
[tsila_wcwm_na,tdrs_wcwm_na] = SILA(wcwm_noadni.age,wcwm_noadni.val,wcwm_noadni.subid,0.25,cp,200);
test_wcwm_na = SILA_estimate(tsila_wcwm_na,wcwm_noadni.age,wcwm_noadni.val,wcwm_noadni.subid,'truncate_aget0','no');

[tsila_study_a,tdrs_study_a] = SILA(study_adni.age,study_adni.val,study_adni.subid,0.25,cp,200);
test_study_a = SILA_estimate(tsila_study_a,study_adni.age,study_adni.val,study_adni.subid,'truncate_aget0','no');
[tsila_study_o,tdrs_study_o] = SILA(study_oasis.age,study_oasis.val,study_oasis.subid,0.25,cp,200);
test_study_o = SILA_estimate(tsila_study_o,study_oasis.age,study_oasis.val,study_oasis.subid,'truncate_aget0','no');
[tsila_study_w,tdrs_study_w] = SILA(study_wisc.age,study_wisc.val,study_wisc.subid,0.25,cp,200);
test_study_w = SILA_estimate(tsila_study_w,study_wisc.age,study_wisc.val,study_wisc.subid,'truncate_aget0','no');
[tsila_study_na,tdrs_study_na] = SILA(study_noadni.age,study_noadni.val,study_noadni.subid,0.25,cp,200);
test_study_na = SILA_estimate(tsila_study_na,study_noadni.age,study_noadni.val,study_noadni.subid,'truncate_aget0','no');

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(tsila_wc_a,  fullfile(output_dir, 'studycomp_wc_adni_full_tsila.csv'));
writetable(tdrs_wc_a,   fullfile(output_dir, 'studycomp_wc_adni_full_tdrs.csv'));
writetable(test_wc_a, fullfile(output_dir, 'studycomp_wc_adni_full_onsets.csv'));

writetable(tsila_wc_o,  fullfile(output_dir, 'studycomp_wc_oasis_full_tsila.csv'));
writetable(tdrs_wc_o,   fullfile(output_dir, 'studycomp_wc_oasis_full_tdrs.csv'));
writetable(test_wc_o, fullfile(output_dir, 'studycomp_wc_oasis_full_onsets.csv'));

writetable(tsila_wc_w,  fullfile(output_dir, 'studycomp_wc_wisc_full_tsila.csv'));
writetable(tdrs_wc_w,   fullfile(output_dir, 'studycomp_wc_wisc_full_tdrs.csv'));
writetable(test_wc_w, fullfile(output_dir, 'studycomp_wc_wisc_full_onsets.csv'));

writetable(tsila_wc_na,  fullfile(output_dir, 'studycomp_wc_noadni_full_tsila.csv'));
writetable(tdrs_wc_na,   fullfile(output_dir, 'studycomp_wc_noadni_full_tdrs.csv'));
writetable(test_wc_na, fullfile(output_dir, 'studycomp_wc_noadni_full_onsets.csv'));

% WCWM
writetable(tsila_wcwm_a,  fullfile(output_dir, 'studycomp_wcwm_adni_full_tsila.csv'));
writetable(tdrs_wcwm_a,   fullfile(output_dir, 'studycomp_wcwm_adni_full_tdrs.csv'));
writetable(test_wcwm_a, fullfile(output_dir, 'studycomp_wcwm_adni_full_onsets.csv'));

writetable(tsila_wcwm_o,  fullfile(output_dir, 'studycomp_wcwm_oasis_full_tsila.csv'));
writetable(tdrs_wcwm_o,   fullfile(output_dir, 'studycomp_wcwm_oasis_full_tdrs.csv'));
writetable(test_wcwm_o, fullfile(output_dir, 'studycomp_wcwm_oasis_full_onsets.csv'));

writetable(tsila_wcwm_w,  fullfile(output_dir, 'studycomp_wcwm_wisc_full_tsila.csv'));
writetable(tdrs_wcwm_w,   fullfile(output_dir, 'studycomp_wcwm_wisc_full_tdrs.csv'));
writetable(test_wcwm_w, fullfile(output_dir, 'studycomp_wcwm_wisc_full_onsets.csv'));

writetable(tsila_wcwm_na,  fullfile(output_dir, 'studycomp_wcwm_noadni_full_tsila.csv'));
writetable(tdrs_wcwm_na,   fullfile(output_dir, 'studycomp_wcwm_noadni_full_tdrs.csv'));
writetable(test_wcwm_na, fullfile(output_dir, 'studycomp_wcwm_noadni_full_onsets.csv'));

% STUDY
writetable(tsila_study_a,  fullfile(output_dir, 'studycomp_study_adni_full_tsila.csv'));
writetable(tdrs_study_a,   fullfile(output_dir, 'studycomp_study_adni_full_tdrs.csv'));
writetable(test_study_a, fullfile(output_dir, 'studycomp_study_adni_full_onsets.csv'));

writetable(tsila_study_o,  fullfile(output_dir, 'studycomp_study_oasis_full_tsila.csv'));
writetable(tdrs_study_o,   fullfile(output_dir, 'studycomp_study_oasis_full_tdrs.csv'));
writetable(test_study_o, fullfile(output_dir, 'studycomp_study_oasis_full_onsets.csv'));

writetable(tsila_study_w,  fullfile(output_dir, 'studycomp_study_wisc_full_tsila.csv'));
writetable(tdrs_study_w,   fullfile(output_dir, 'studycomp_study_wisc_full_tdrs.csv'));
writetable(test_study_w, fullfile(output_dir, 'studycomp_study_wisc_full_onsets.csv'));

writetable(tsila_study_na,  fullfile(output_dir, 'studycomp_study_noadni_full_tsila.csv'));
writetable(tdrs_study_na,   fullfile(output_dir, 'studycomp_study_noadni_full_tdrs.csv'));
writetable(test_study_na, fullfile(output_dir, 'studycomp_study_noadni_full_onsets.csv'));

