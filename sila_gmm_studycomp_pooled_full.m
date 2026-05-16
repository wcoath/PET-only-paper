function sila_gmm_studycomp_pooled_full()
% SILA_GMM_STUDYCOMP_POOLED_FULL
%
% Full-sample (non-bootstrapped) companion to
% sila_gmm_studycomp_pooled_bootstrap.m. For each pooled processing
% pipeline (WC / WCWM / SITE), this script:
%
%   1. Fits a 2-component Gaussian mixture model to the per-subject
%      baseline (lowest-age) value to derive the positivity threshold
%      as mu_low + 2*sigma_low. This mirrors the threshold logic used
%      inside SILA_hybrid_bootstrap with use_gmm = true and
%      gmm_input = 'baseline'.
%   2. Runs SILA on the full sample using that threshold.
%   3. Estimates subject-level onset ages with SILA_estimate.
%   4. Writes one CSV per output type using the naming convention:
%        full_studycomp_{proc}_fulldata_pooled_full_{tsila|tdrs|onsets|gmm}.csv
%
% These outputs feed the R-side density / trajectory / pointrange
% plotting scripts as the "full-sample reference" alongside the
% bootstrap CIs.

addpath('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main')

% =========================================================================
% 0.  LOAD AND SPLIT DATA
% =========================================================================
t = readtable('G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/MR-free_suvr_cl_combined_full_adjustment_studycomparison.csv');
t = t(:,{'subid', 'pet_age', 'cl', 'tracer', 'cohort', 'proc'});
t = renamevars(t, 'pet_age', 'age');
t = renamevars(t, 'cl',      'val');

wc    = t(strcmp(t.proc, 'WC'),   :);
wcwm  = t(strcmp(t.proc, 'WCWM'), :);
study = t(strcmp(t.proc, 'SITE'), :);

output_dir = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output';

% =========================================================================
% 1.  RUN EACH POOLED FIT
% =========================================================================
run_full_pipeline(wc,    'wc',    output_dir);
run_full_pipeline(wcwm,  'wcwm',  output_dir);
run_full_pipeline(study, 'study', output_dir);

end % main


% =========================================================================
% LOCAL: full-sample SILA + GMM pipeline for one proc
% =========================================================================
function run_full_pipeline(data, proc_label, output_dir)

    fprintf('\n=== Full-sample fit: proc = %s (n_obs = %d) ===\n', ...
        proc_label, height(data));

    age   = data.age;
    val   = data.val;
    subid = data.subid;

    % ---- Derive threshold from full-sample 2-component GMM --------------
    gmm_row = fit_gmm_threshold(subid, age, val, ...
        'gmm_input',      'baseline', ...
        'gmm_n_sd',       2, ...
        'gmm_replicates', 5);

    if isnan(gmm_row.threshold)
        warning('GMM threshold is NaN for proc %s -- skipping.', proc_label);
        return
    end

    fprintf('  GMM threshold = %.3f  (mu_low = %.3f, sigma_low = %.3f, w_low = %.3f)\n', ...
        gmm_row.threshold, gmm_row.mu_low, gmm_row.sigma_low, gmm_row.weight_low);

    % ---- Fit SILA on the full sample using that threshold ---------------
    [tsila, tdrs] = SILA(age, val, subid, 0.25, gmm_row.threshold, 200);

    % ---- Subject-level onset estimates ----------------------------------
    test = SILA_estimate(tsila, age, val, subid, 'truncate_aget0', 'no');

    % ---- Build one-row GMM table ----------------------------------------
    gmm_table = struct2table(gmm_row, 'AsArray', true);

    % ---- Write outputs --------------------------------------------------
    base_name = sprintf('full_studycomp_%s_fulldata_pooled_full', proc_label);

    writetable(tsila,     fullfile(output_dir, [base_name '_tsila.csv']));
    writetable(tdrs,      fullfile(output_dir, [base_name '_tdrs.csv']));
    writetable(test,      fullfile(output_dir, [base_name '_onsets.csv']));
    writetable(gmm_table, fullfile(output_dir, [base_name '_gmm.csv']));

    fprintf('  Wrote: %s_{tsila,tdrs,onsets,gmm}.csv\n', base_name);

end


% =========================================================================
% LOCAL: fit a 2-component GMM and derive the threshold
%
% Mirrors fit_gmm_threshold inside SILA_hybrid_bootstrap.m so that the
% full-sample threshold is derived using exactly the same procedure as
% the per-replicate bootstrap thresholds.
%
%   gmm_input options: 'baseline' (default) | 'last' | 'average' | 'all'
%   gmm_n_sd         : multiplier on sigma_low for the threshold (default 2)
%   gmm_replicates   : EM restarts in fitgmdist (default 5)
% =========================================================================
function row = fit_gmm_threshold(subid, age, val, varargin)

    p = inputParser();
    addParameter(p, 'gmm_input',      'baseline', ...
        @(x) ismember(x, {'baseline','last','average','all'}));
    addParameter(p, 'gmm_n_sd',       2, @(x) isnumeric(x) && isscalar(x));
    addParameter(p, 'gmm_replicates', 5, @(x) isnumeric(x) && isscalar(x) && x >= 1);
    parse(p, varargin{:});
    opts = p.Results;

    subid = subid(:);
    age   = age(:);
    val   = val(:);

    switch opts.gmm_input
        case 'baseline'
            x = per_subject_value(subid, age, val, 'first');
        case 'last'
            x = per_subject_value(subid, age, val, 'last');
        case 'average'
            uids = unique(subid);
            x    = nan(numel(uids), 1);
            for i = 1:numel(uids)
                x(i) = mean(val(subid == uids(i)), 'omitnan');
            end
        case 'all'
            x = val;
    end

    x = x(~isnan(x));
    x = x(:);

    if numel(x) < 4
        error('GMM needs at least 4 observations to fit 2 components (got %d)', numel(x));
    end

    gm = fitgmdist(x, 2, ...
        'Replicates',          opts.gmm_replicates, ...
        'CovarianceType',      'diagonal', ...
        'RegularizationValue', 1e-6, ...
        'Options',             statset('MaxIter', 500));

    mu = gm.mu(:);
    [mu_sorted, sort_idx] = sort(mu, 'ascend');
    low_idx  = sort_idx(1);
    high_idx = sort_idx(2);

    sigmas = sqrt(squeeze(gm.Sigma));
    sigmas = sigmas(:);

    weights = gm.ComponentProportion(:);

    row = struct();
    row.mu_low        = mu_sorted(1);
    row.mu_high       = mu_sorted(2);
    row.sigma_low     = sigmas(low_idx);
    row.sigma_high    = sigmas(high_idx);
    row.weight_low    = weights(low_idx);
    row.weight_high   = weights(high_idx);
    row.threshold     = row.mu_low + opts.gmm_n_sd * row.sigma_low;
    row.n_sd          = opts.gmm_n_sd;
    row.low_is_larger = row.weight_low >= row.weight_high;
    row.n_input       = numel(x);
    row.converged     = gm.Converged;
    row.negloglik     = gm.NegativeLogLikelihood;
    row.aic           = gm.AIC;
    row.bic           = gm.BIC;
    row.gmm_input     = {opts.gmm_input};

end


% =========================================================================
% LOCAL: pick first or last non-NaN value per subject by age
% =========================================================================
function x = per_subject_value(subid, age, val, which_end)
    uids = unique(subid);
    x    = nan(numel(uids), 1);
    switch which_end
        case 'first', sort_dir = 'ascend';
        case 'last',  sort_dir = 'descend';
    end
    for i = 1:numel(uids)
        mask        = subid == uids(i);
        ages_i      = age(mask);
        vals_i      = val(mask);
        [~, ord]    = sort(ages_i, sort_dir);
        vals_sorted = vals_i(ord);
        idx_valid   = find(~isnan(vals_sorted), 1, 'first');
        if ~isempty(idx_valid)
            x(i) = vals_sorted(idx_valid);
        end
    end
end
