function sila_studycomp_fullsample_pooled()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison_demog.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');
wc   = t(strcmp(t.proc, 'WC'),   :);
wcwm   = t(strcmp(t.proc, 'WCWM'),   :);
study   = t(strcmp(t.proc, 'SITE'),   :);

cp = 20;

[tsila_wc,tdrs_wc] = SILA(wc.age,wc.val,wc.subid,0.25,cp,200);
test_wc = SILA_estimate(tsila_wc,wc.age,wc.val,wc.subid,'truncate_aget0','no');

[tsila_wcwm,tdrs_wcwm] = SILA(wcwm.age,wcwm.val,wcwm.subid,0.25,cp,200);
test_wcwm = SILA_estimate(tsila_wcwm,wcwm.age,wcwm.val,wcwm.subid,'truncate_aget0','no');

[tsila_study,tdrs_study] = SILA(study.age,study.val,study.subid,0.25,cp,200);
test_study = SILA_estimate(tsila_study,study.age,study.val,study.subid,'truncate_aget0','no');

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% WC
writetable(tsila_wc,  fullfile(output_dir, 'studycomp_wc_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wc,   fullfile(output_dir, 'studycomp_wc_fulldata_pooled_full_tdrs.csv'));
writetable(test_wc, fullfile(output_dir, 'studycomp_wc_fulldata_pooled_full_onsets.csv'));


% WCWM
writetable(tsila_wcwm,  fullfile(output_dir, 'studycomp_wcwm_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_wcwm,   fullfile(output_dir, 'studycomp_wcwm_fulldata_pooled_full_tdrs.csv'));
writetable(test_wcwm, fullfile(output_dir, 'studycomp_wcwm_fulldata_pooled_full_onsets.csv'));

% STUDY
writetable(tsila_study,  fullfile(output_dir, 'studycomp_study_fulldata_pooled_full_tsila.csv'));
writetable(tdrs_study,   fullfile(output_dir, 'studycomp_study_fulldata_pooled_full_tdrs.csv'));
writetable(test_study, fullfile(output_dir, 'studycomp_study_fulldata_pooled_full_onsets.csv'));



