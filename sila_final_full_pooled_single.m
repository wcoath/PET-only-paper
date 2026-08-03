function sila_final_full_pooled_single()

% previous function that prepares these data is prep_centiloids.R and
% use full sample (no holdout)
addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

%load dataset
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv');
t = t(t.drop_flag == 0, :); %drop scans so we only have single tracer trajectories
t = t(:,{'subid', 'pet_age', 'cl', 'tracer','cohort','proc'}); 
% rename columns
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl', 'val');
wc   = t(strcmp(t.proc, 'TEMPOS-WC'),   :);
wcwm   = t(strcmp(t.proc, 'TEMPOS-COMP'),   :);
cp = 20;

[tsila_wc,tdrs_wc] = SILA(wc.age,wc.val,wc.subid,0.25,cp,200);
test_wc = SILA_estimate(tsila_wc,wc.age,wc.val,wc.subid,'truncate_aget0','yes','extrap_years',max(tsila_wc.adtime));

[tsila_wcwm,tdrs_wcwm] = SILA(wcwm.age,wcwm.val,wcwm.subid,0.25,cp,200);
test_wcwm = SILA_estimate(tsila_wcwm,wcwm.age,wcwm.val,wcwm.subid,'truncate_aget0','yes','extrap_years',max(tsila_wcwm.adtime));

% Save to file:
output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/final_full_pooled_models';

% WC
writetable(tsila_wc,  fullfile(output_dir, 'wc_final_pooled_single_tsila.csv'));
writetable(tdrs_wc,   fullfile(output_dir, 'wc_final_pooled_single_tdrs.csv'));
writetable(test_wc, fullfile(output_dir, 'wc_final_pooled_single_onsets.csv'));


% WCWM
writetable(tsila_wcwm,  fullfile(output_dir, 'wcwm_final_pooled_single_tsila.csv'));
writetable(tdrs_wcwm,   fullfile(output_dir, 'wcwm_final_pooled_single_tdrs.csv'));
writetable(test_wcwm, fullfile(output_dir, 'wcwm_final_pooled_single_onsets.csv'));
