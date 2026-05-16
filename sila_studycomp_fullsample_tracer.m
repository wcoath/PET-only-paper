function sila_studycomp_fullsample_tracer()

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

wc_fbp = wc(strcmp(wc.tracer, 'FBP'), :);
wc_pib = wc(strcmp(wc.tracer, 'PiB'), :);
wc_fbb = wc(strcmp(wc.tracer, 'FBB'), :);

wcwm_fbp = wcwm(strcmp(wcwm.tracer, 'FBP'), :);
wcwm_pib = wcwm(strcmp(wcwm.tracer, 'PiB'), :);
wcwm_fbb = wcwm(strcmp(wcwm.tracer, 'FBB'), :);

study_fbp = study(strcmp(study.tracer, 'FBP'), :);
study_pib = study(strcmp(study.tracer, 'PiB'), :);
study_fbb = study(strcmp(study.tracer, 'FBB'), :);

cp = 20;

[tsila_wc_fbp,tdrs_wc_fbp] = SILA(wc_fbp.age,wc_fbp.val,wc_fbp.subid,0.25,cp,200);
test_wc_fbp = SILA_estimate(tsila_wc_fbp,wc_fbp.age,wc_fbp.val,wc_fbp.subid,'truncate_aget0','no');
[tsila_wc_pib,tdrs_wc_pib] = SILA(wc_pib.age,wc_pib.val,wc_pib.subid,0.25,cp,200);
test_wc_pib = SILA_estimate(tsila_wc_pib,wc_pib.age,wc_pib.val,wc_pib.subid,'truncate_aget0','no');
[tsila_wc_fbb,tdrs_wc_fbb] = SILA(wc_fbb.age,wc_fbb.val,wc_fbb.subid,0.25,cp,200);
test_wc_fbb = SILA_estimate(tsila_wc_fbb,wc_fbb.age,wc_fbb.val,wc_fbb.subid,'truncate_aget0','no');

[tsila_wcwm_fbp,tdrs_wcwm_fbp] = SILA(wcwm_fbp.age,wcwm_fbp.val,wcwm_fbp.subid,0.25,cp,200);
test_wcwm_fbp = SILA_estimate(tsila_wcwm_fbp,wcwm_fbp.age,wcwm_fbp.val,wcwm_fbp.subid,'truncate_aget0','no');
[tsila_wcwm_pib,tdrs_wcwm_pib] = SILA(wcwm_pib.age,wcwm_pib.val,wcwm_pib.subid,0.25,cp,200);
test_wcwm_pib = SILA_estimate(tsila_wcwm_pib,wcwm_pib.age,wcwm_pib.val,wcwm_pib.subid,'truncate_aget0','no');
[tsila_wcwm_fbb,tdrs_wcwm_fbb] = SILA(wcwm_fbb.age,wcwm_fbb.val,wcwm_fbb.subid,0.25,cp,200);
test_wcwm_fbb = SILA_estimate(tsila_wcwm_fbb,wcwm_fbb.age,wcwm_fbb.val,wcwm_fbb.subid,'truncate_aget0','no');

[tsila_study_fbp,tdrs_study_fbp] = SILA(study_fbp.age,study_fbp.val,study_fbp.subid,0.25,cp,200);
test_study_fbp = SILA_estimate(tsila_study_fbp,study_fbp.age,study_fbp.val,study_fbp.subid,'truncate_aget0','no');
[tsila_study_pib,tdrs_study_pib] = SILA(study_pib.age,study_pib.val,study_pib.subid,0.25,cp,200);
test_study_pib = SILA_estimate(tsila_study_pib,study_pib.age,study_pib.val,study_pib.subid,'truncate_aget0','no');
[tsila_study_fbb,tdrs_study_fbb] = SILA(study_fbb.age,study_fbb.val,study_fbb.subid,0.25,cp,200);
test_study_fbb = SILA_estimate(tsila_study_fbb,study_fbb.age,study_fbb.val,study_fbb.subid,'truncate_aget0','no');

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(tsila_wc_fbp,  fullfile(output_dir, 'studycomp_wc_fbp_full_tsila.csv'));
writetable(tdrs_wc_fbp,   fullfile(output_dir, 'studycomp_wc_fbp_full_tdrs.csv'));
writetable(test_wc_fbp, fullfile(output_dir, 'studycomp_wc_fbp_full_onsets.csv'));

 
writetable(tsila_wc_pib,  fullfile(output_dir, 'studycomp_wc_pib_full_tsila.csv'));
writetable(tdrs_wc_pib,   fullfile(output_dir, 'studycomp_wc_pib_full_tdrs.csv'));
writetable(test_wc_pib, fullfile(output_dir, 'studycomp_wc_pib_full_onsets.csv'));

writetable(tsila_wc_fbb,  fullfile(output_dir, 'studycomp_wc_fbb_full_tsila.csv'));
writetable(tdrs_wc_fbb,   fullfile(output_dir, 'studycomp_wc_fbb_full_tdrs.csv'));
writetable(test_wc_fbb, fullfile(output_dir, 'studycomp_wc_fbb_full_onsets.csv'));

% WCWM
writetable(tsila_wcwm_fbp,  fullfile(output_dir, 'studycomp_wcwm_fbp_full_tsila.csv'));
writetable(tdrs_wcwm_fbp,   fullfile(output_dir, 'studycomp_wcwm_fbp_full_tdrs.csv'));
writetable(test_wcwm_fbp, fullfile(output_dir, 'studycomp_wcwm_fbp_full_onsets.csv'));

 
writetable(tsila_wcwm_pib,  fullfile(output_dir, 'studycomp_wcwm_pib_full_tsila.csv'));
writetable(tdrs_wcwm_pib,   fullfile(output_dir, 'studycomp_wcwm_pib_full_tdrs.csv'));
writetable(test_wcwm_pib, fullfile(output_dir, 'studycomp_wcwm_pib_full_onsets.csv'));

writetable(tsila_wcwm_fbb,  fullfile(output_dir, 'studycomp_wcwm_fbb_full_tsila.csv'));
writetable(tdrs_wcwm_fbb,   fullfile(output_dir, 'studycomp_wcwm_fbb_full_tdrs.csv'));
writetable(test_wcwm_fbb, fullfile(output_dir, 'studycomp_wcwm_fbb_full_onsets.csv'));

% STUDY
writetable(tsila_study_fbp,  fullfile(output_dir, 'studycomp_study_fbp_full_tsila.csv'));
writetable(tdrs_study_fbp,   fullfile(output_dir, 'studycomp_study_fbp_full_tdrs.csv'));
writetable(test_study_fbp, fullfile(output_dir, 'studycomp_study_fbp_full_onsets.csv'));

 
writetable(tsila_study_pib,  fullfile(output_dir, 'studycomp_study_pib_full_tsila.csv'));
writetable(tdrs_study_pib,   fullfile(output_dir, 'studycomp_study_pib_full_tdrs.csv'));
writetable(test_study_pib, fullfile(output_dir, 'studycomp_study_pib_full_onsets.csv'));

writetable(tsila_study_fbb,  fullfile(output_dir, 'studycomp_study_fbb_full_tsila.csv'));
writetable(tdrs_study_fbb,   fullfile(output_dir, 'studycomp_study_fbb_full_tdrs.csv'));
writetable(test_study_fbb, fullfile(output_dir, 'studycomp_study_fbb_full_onsets.csv'));
