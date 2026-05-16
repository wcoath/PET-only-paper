function sila_studycomp_fullsample_cohort_tracer()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');
wc  = t(strcmp(t.proc, 'WC'),   :);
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


[tsila_wc_a_fbp,tdrs_wc_a_fbp] = SILA(wc_adni_fbp.age,wc_adni_fbp.val,wc_adni_fbp.subid,0.25,cp,200);
test_wc_a_fbp = SILA_estimate(tsila_wc_a_fbp,wc_adni_fbp.age,wc_adni_fbp.val,wc_adni_fbp.subid,'truncate_aget0','no');
[tsila_wc_a_fbb,tdrs_wc_a_fbb] = SILA(wc_adni_fbb.age,wc_adni_fbb.val,wc_adni_fbb.subid,0.25,cp,200);
test_wc_a_fbb = SILA_estimate(tsila_wc_a_fbb,wc_adni_fbb.age,wc_adni_fbb.val,wc_adni_fbb.subid,'truncate_aget0','no');
[tsila_wc_o_pib,tdrs_wc_o_pib] = SILA(wc_oasis_pib.age,wc_oasis_pib.val,wc_oasis_pib.subid,0.25,cp,200);
test_wc_o_pib = SILA_estimate(tsila_wc_o_pib,wc_oasis_pib.age,wc_oasis_pib.val,wc_oasis_pib.subid,'truncate_aget0','no');
[tsila_wc_o_fbp,tdrs_wc_o_fbp] = SILA(wc_oasis_fbp.age,wc_oasis_fbp.val,wc_oasis_fbp.subid,0.25,cp,200);
test_wc_o_fbp = SILA_estimate(tsila_wc_o_fbp,wc_oasis_fbp.age,wc_oasis_fbp.val,wc_oasis_fbp.subid,'truncate_aget0','no');
[tsila_wc_w_pib,tdrs_wc_w_pib] = SILA(wc_wisc_pib.age,wc_wisc_pib.val,wc_wisc_pib.subid,0.25,cp,200);
test_wc_w_pib = SILA_estimate(tsila_wc_w_pib,wc_wisc_pib.age,wc_wisc_pib.val,wc_wisc_pib.subid,'truncate_aget0','no');

[tsila_wcwm_a_fbp,tdrs_wcwm_a_fbp] = SILA(wcwm_adni_fbp.age,wcwm_adni_fbp.val,wcwm_adni_fbp.subid,0.25,cp,200);
test_wcwm_a_fbp = SILA_estimate(tsila_wcwm_a_fbp,wcwm_adni_fbp.age,wcwm_adni_fbp.val,wcwm_adni_fbp.subid,'truncate_aget0','no');
[tsila_wcwm_a_fbb,tdrs_wcwm_a_fbb] = SILA(wcwm_adni_fbb.age,wcwm_adni_fbb.val,wcwm_adni_fbb.subid,0.25,cp,200);
test_wcwm_a_fbb = SILA_estimate(tsila_wcwm_a_fbb,wcwm_adni_fbb.age,wcwm_adni_fbb.val,wcwm_adni_fbb.subid,'truncate_aget0','no');
[tsila_wcwm_o_pib,tdrs_wcwm_o_pib] = SILA(wcwm_oasis_pib.age,wcwm_oasis_pib.val,wcwm_oasis_pib.subid,0.25,cp,200);
test_wcwm_o_pib = SILA_estimate(tsila_wcwm_o_pib,wcwm_oasis_pib.age,wcwm_oasis_pib.val,wcwm_oasis_pib.subid,'truncate_aget0','no');
%[tsila_wcwm_o_fbp,tdrs_wcwm_o_fbp] = SILA(wcwm_oasis_fbp.age,wcwm_oasis_fbp.val,wcwm_oasis_fbp.subid,0.25,cp,200);
%test_wcwm_o_fbp = SILA_estimate(tsila_wcwm_o_fbp,wcwm_oasis_fbp.age,wcwm_oasis_fbp.val,wcwm_oasis_fbp.subid,'truncate_aget0','no');
[tsila_wcwm_w_pib,tdrs_wcwm_w_pib] = SILA(wcwm_wisc_pib.age,wcwm_wisc_pib.val,wcwm_wisc_pib.subid,0.25,cp,200);
test_wcwm_w_pib = SILA_estimate(tsila_wcwm_w_pib,wcwm_wisc_pib.age,wcwm_wisc_pib.val,wcwm_wisc_pib.subid,'truncate_aget0','no');

[tsila_study_a_fbp,tdrs_study_a_fbp] = SILA(study_adni_fbp.age,study_adni_fbp.val,study_adni_fbp.subid,0.25,cp,200);
test_study_a_fbp = SILA_estimate(tsila_study_a_fbp,study_adni_fbp.age,study_adni_fbp.val,study_adni_fbp.subid,'truncate_aget0','no');
[tsila_study_a_fbb,tdrs_study_a_fbb] = SILA(study_adni_fbb.age,study_adni_fbb.val,study_adni_fbb.subid,0.25,cp,200);
test_study_a_fbb = SILA_estimate(tsila_study_a_fbb,study_adni_fbb.age,study_adni_fbb.val,study_adni_fbb.subid,'truncate_aget0','no');
[tsila_study_o_pib,tdrs_study_o_pib] = SILA(study_oasis_pib.age,study_oasis_pib.val,study_oasis_pib.subid,0.25,cp,200);
test_study_o_pib = SILA_estimate(tsila_study_o_pib,study_oasis_pib.age,study_oasis_pib.val,study_oasis_pib.subid,'truncate_aget0','no');
[tsila_study_o_fbp,tdrs_study_o_fbp] = SILA(study_oasis_fbp.age,study_oasis_fbp.val,study_oasis_fbp.subid,0.25,cp,200);
test_study_o_fbp = SILA_estimate(tsila_study_o_fbp,study_oasis_fbp.age,study_oasis_fbp.val,study_oasis_fbp.subid,'truncate_aget0','no');
[tsila_study_w_pib,tdrs_study_w_pib] = SILA(study_wisc_pib.age,study_wisc_pib.val,study_wisc_pib.subid,0.25,cp,200);
test_study_w_pib = SILA_estimate(tsila_study_w_pib,study_wisc_pib.age,study_wisc_pib.val,study_wisc_pib.subid,'truncate_aget0','no');

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(tsila_wc_a_fbp,  fullfile(output_dir, 'studycomp_wc_adni_fbp_full_tsila.csv'));
writetable(tdrs_wc_a_fbp,   fullfile(output_dir, 'studycomp_wc_adni_fbp_full_tdrs.csv'));
writetable(test_wc_a_fbp, fullfile(output_dir, 'studycomp_wc_adni_fbp_full_onsets.csv'));
writetable(tsila_wc_a_fbb,  fullfile(output_dir, 'studycomp_wc_adni_fbb_full_tsila.csv'));
writetable(tdrs_wc_a_fbb,   fullfile(output_dir, 'studycomp_wc_adni_fbb_full_tdrs.csv'));
writetable(test_wc_a_fbb, fullfile(output_dir, 'studycomp_wc_adni_fbb_full_onsets.csv'));
writetable(tsila_wc_o_pib,  fullfile(output_dir, 'studycomp_wc_oasis_pib_full_tsila.csv'));
writetable(tdrs_wc_o_pib,   fullfile(output_dir, 'studycomp_wc_oasis_pib_full_tdrs.csv'));
writetable(test_wc_o_pib, fullfile(output_dir, 'studycomp_wc_oasis_pib_full_onsets.csv'));
writetable(tsila_wc_o_fbp,  fullfile(output_dir, 'studycomp_wc_oasis_fbp_full_tsila.csv'));
writetable(tdrs_wc_o_fbp,   fullfile(output_dir, 'studycomp_wc_oasis_fbp_full_tdrs.csv'));
writetable(test_wc_o_fbp, fullfile(output_dir, 'studycomp_wc_oasis_fbp_full_onsets.csv'));
writetable(tsila_wc_w_pib,  fullfile(output_dir, 'studycomp_wc_wisc_pib_full_tsila.csv'));
writetable(tdrs_wc_w_pib,   fullfile(output_dir, 'studycomp_wc_wisc_pib_full_tdrs.csv'));
writetable(test_wc_w_pib, fullfile(output_dir, 'studycomp_wc_wisc_pib_full_onsets.csv'));

% WCWM
writetable(tsila_wcwm_a_fbp,  fullfile(output_dir, 'studycomp_wcwm_adni_fbp_full_tsila.csv'));
writetable(tdrs_wcwm_a_fbp,   fullfile(output_dir, 'studycomp_wcwm_adni_fbp_full_tdrs.csv'));
writetable(test_wcwm_a_fbp, fullfile(output_dir, 'studycomp_wcwm_adni_fbp_full_onsets.csv'));
writetable(tsila_wcwm_a_fbb,  fullfile(output_dir, 'studycomp_wcwm_adni_fbb_full_tsila.csv'));
writetable(tdrs_wcwm_a_fbb,   fullfile(output_dir, 'studycomp_wcwm_adni_fbb_full_tdrs.csv'));
writetable(test_wcwm_a_fbb, fullfile(output_dir, 'studycomp_wcwm_adni_fbb_full_onsets.csv'));
writetable(tsila_wcwm_o_pib,  fullfile(output_dir, 'studycomp_wcwm_oasis_pib_full_tsila.csv'));
writetable(tdrs_wcwm_o_pib,   fullfile(output_dir, 'studycomp_wcwm_oasis_pib_full_tdrs.csv'));
writetable(test_wcwm_o_pib, fullfile(output_dir, 'studycomp_wcwm_oasis_pib_full_onsets.csv'));
%writetable(tsila_wcwm_o_fbp,  fullfile(output_dir, 'studycomp_wcwm_oasis_fbp_full_tsila.csv'));
%writetable(tdrs_wcwm_o_fbp,   fullfile(output_dir, 'studycomp_wcwm_oasis_fbp_full_tdrs.csv'));
%writetable(test_wcwm_o_fbp, fullfile(output_dir, 'studycomp_wcwm_oasis_fbp_full_onsets.csv'));
writetable(tsila_wcwm_w_pib,  fullfile(output_dir, 'studycomp_wcwm_wisc_pib_full_tsila.csv'));
writetable(tdrs_wcwm_w_pib,   fullfile(output_dir, 'studycomp_wcwm_wisc_pib_full_tdrs.csv'));
writetable(test_wcwm_w_pib, fullfile(output_dir, 'studycomp_wcwm_wisc_pib_full_onsets.csv'));

% STUDY
writetable(tsila_study_a_fbp,  fullfile(output_dir, 'studycomp_study_adni_fbp_full_tsila.csv'));
writetable(tdrs_study_a_fbp,   fullfile(output_dir, 'studycomp_study_adni_fbp_full_tdrs.csv'));
writetable(test_study_a_fbp, fullfile(output_dir, 'studycomp_study_adni_fbp_full_onsets.csv'));
writetable(tsila_study_a_fbb,  fullfile(output_dir, 'studycomp_study_adni_fbb_full_tsila.csv'));
writetable(tdrs_study_a_fbb,   fullfile(output_dir, 'studycomp_study_adni_fbb_full_tdrs.csv'));
writetable(test_study_a_fbb, fullfile(output_dir, 'studycomp_study_adni_fbb_full_onsets.csv'));
writetable(tsila_study_o_pib,  fullfile(output_dir, 'studycomp_study_oasis_pib_full_tsila.csv'));
writetable(tdrs_study_o_pib,   fullfile(output_dir, 'studycomp_study_oasis_pib_full_tdrs.csv'));
writetable(test_study_o_pib, fullfile(output_dir, 'studycomp_study_oasis_pib_full_onsets.csv'));
writetable(tsila_study_o_fbp,  fullfile(output_dir, 'studycomp_study_oasis_fbp_full_tsila.csv'));
writetable(tdrs_study_o_fbp,   fullfile(output_dir, 'studycomp_study_oasis_fbp_full_tdrs.csv'));
writetable(test_study_o_fbp, fullfile(output_dir, 'studycomp_study_oasis_fbp_full_onsets.csv'));
writetable(tsila_study_w_pib,  fullfile(output_dir, 'studycomp_study_wisc_pib_full_tsila.csv'));
writetable(tdrs_study_w_pib,   fullfile(output_dir, 'studycomp_study_wisc_pib_full_tdrs.csv'));
writetable(test_study_w_pib, fullfile(output_dir, 'studycomp_study_wisc_pib_full_onsets.csv'));

