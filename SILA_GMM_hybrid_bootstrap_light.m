function [boot_tsila, boot_tdrs, boot_onsets, boot_data, ci_table, boot_gmm] = ...
    SILA_GMM_hybrid_bootstrap_light(age, val, subid, dt, val0, maxi, B, varargin)
% SILA_GMM_HYBRID_BOOTSTRAP_LIGHT  Stratified hybrid bootstrap for SILA uncertainty estimation
%
%   [boot_tsila, boot_tdrs, boot_onsets, boot_data, ci_table, boot_gmm] = ...
%       SILA_hybrid_bootstrap(age, val, subid, dt, val0, maxi, B)
%
%   Runs B bootstrap replicates of the SILA pipeline using a stratified
%   cluster bootstrap with Gaussian noise injection for sparse strata.
%   Subject-level onset age estimates and 95% CIs are returned alongside
%   per-replicate SILA model outputs.
%
%   When val0 is supplied (scalar), every replicate uses that fixed
%   threshold as the SILA initial condition. When val0 is left empty
%   (or 'use_gmm' is set to true), each replicate fits a 2-component
%   Gaussian mixture model to the bootstrap data and derives its own
%   threshold as mu_low + 2*sigma_low, where mu_low/sigma_low come from
%   the lower-mean component (which is also expected to be the larger
%   mixing-proportion component for typical biomarker distributions).
%   Per-replicate GMM parameters are returned in boot_gmm.
%
%   INPUT ARGUMENTS
%   -----------------------------------------------------------------------
%   age     - numeric vector: age at each observation (tall format)
%   val     - numeric vector: biomarker value at each observation
%   subid   - numeric vector: subject identifier for each observation
%   dt      - scalar: Euler integration step size in years (e.g. 0.25)
%   val0    - scalar: biomarker positivity threshold (defines t = 0).
%             Pass [] (empty) to derive the threshold via GMM on each
%             replicate (equivalent to setting 'use_gmm' to true).
%   maxi    - scalar: maximum integration iterations (e.g. 100-200)
%   B       - scalar: number of bootstrap replicates (e.g. 100)
%
%   OPTIONAL NAME-VALUE PAIRS
%   -----------------------------------------------------------------------
%   'n_bins'        - number of value bins for stratification (default: 10)
%   'sparse_thresh' - max subjects per bin before treated as sparse (default: 2)
%   'sigma_frac'    - fraction of overall val SD used as sparse noise (default: 0.05)
%   'sk'            - fixed LOESS smoothing kernel passed to SILA (default: auto)
%   'align_event'   - alignment event for SILA_estimate: 'first','last','all' (default: 'last')
%   'truncate_aget0'- truncation option for SILA_estimate: 'yes' or 'no' (default: 'yes')
%   'extrap_years'  - extrapolation window passed to SILA_estimate. Either:
%                       * a positive numeric scalar (the same fixed window is
%                         used for every replicate), or
%                       * the string 'max_adtime', in which case each
%                         replicate uses extrap_years = max(tsila_b.adtime)
%                         for THAT replicate's fitted curve. This mirrors
%                         sila_final_full_pooled_single.m, where the single
%                         fit is estimated with extrap_years = max(tsila.adtime).
%                     Default: 3 (matches SILA_estimate's own default).
%   'verbose'       - print progress to console: true/false (default: true)
%   'use_gmm'       - if true, fit a 2-component GMM per replicate to derive
%                     the threshold (mu_low + 2*sigma_low). Automatically
%                     enabled when val0 is empty. Default: false.
%   'gmm_n_sd'      - number of SDs above the lower component mean used to
%                     define the threshold. Default: 2.
%   'gmm_input'     - which observation(s) per subject to feed the GMM:
%                     'baseline' - earliest (lowest-age) visit per subject (default)
%                     'last'     - latest (oldest-age) visit per subject
%                     'average'  - mean of all observations per subject
%                     'all'      - every observation used directly
%   'gmm_replicates'- number of EM restarts within fitgmdist (default: 5)
%   'save_boot_data'   - if false, do not retain the per-replicate raw
%                        bootstrap dataset (boot_data is returned empty).
%                        Useful for large B where this table dominates memory
%                        and disk usage. Default: true.
%   'save_boot_onsets' - if false, do not retain per-replicate subject onset
%                        rows (boot_onsets is returned empty). The ci_table
%                        is still computed correctly because it is built
%                        on-the-fly from each replicate's onsets before they
%                        are discarded. Default: true.
%
%   OUTPUT ARGUMENTS
%   -----------------------------------------------------------------------
%   boot_tsila  - table: stacked SILA value-vs-time curves for all replicates
%                 columns: [val, time, adtime, mrate, sdrate, nsubs, sdval, ci95,
%                           skern, bootstrap]
%   boot_tdrs   - table: stacked discrete rate-sampling tables for all replicates
%                 columns: [val, rate, ratestd, npos, tot, ci, skern, bootstrap]
%   boot_onsets - table: stacked subject onset estimates for all replicates
%                 columns: [orig_subid, estaget0, bootstrap]
%   boot_data   - table: stacked bootstrap datasets including the original
%                 columns: [orig_subid, age, val, bootstrap]
%   ci_table    - table: per-subject 95% CI summary across all replicates
%                 columns: [orig_subid, n_obs, mean, median, lower, upper, ci_length]
%   boot_gmm    - table: per-replicate GMM parameters (empty when use_gmm=false)
%                 columns: [bootstrap, mu_low, mu_high, sigma_low, sigma_high,
%                           weight_low, weight_high, threshold, n_sd,
%                           low_is_larger, n_input, converged,
%                           negloglik, aic, bic, gmm_input]
%
%   EXAMPLE USAGE
%   -----------------------------------------------------------------------
%   % Fixed threshold (original behaviour)
%   [bt, bd, bo, bdat, ci] = SILA_hybrid_bootstrap( ...
%       central.age, central.val, central.subid, 0.25, 20, 200, 100);
%
%   % GMM-derived threshold per replicate
%   [bt, bd, bo, bdat, ci, bgmm] = SILA_hybrid_bootstrap( ...
%       central.age, central.val, central.subid, 0.25, [], 200, 100, ...
%       'use_gmm', true);
%
%   SEE ALSO: SILA, ILLA, SILA_estimate, fitgmdist

% =========================================================================
% 0.  PARSE INPUTS
% =========================================================================
p = inputParser();
addRequired(p, 'age',   @(x) isnumeric(x) && isvector(x));
addRequired(p, 'val',   @(x) isnumeric(x) && isvector(x));
addRequired(p, 'subid', @(x) isnumeric(x) && isvector(x));
addRequired(p, 'dt',    @(x) isnumeric(x) && isscalar(x));
addRequired(p, 'val0',  @(x) isnumeric(x) && (isempty(x) || isscalar(x)));
addRequired(p, 'maxi',  @(x) isnumeric(x) && isscalar(x));
addRequired(p, 'B',     @(x) isnumeric(x) && isscalar(x));

addParameter(p, 'n_bins',         10,     @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'sparse_thresh',  2,      @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'sigma_frac',     0.05,   @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'sk',             [],     @(x) isnumeric(x));
addParameter(p, 'align_event',    'last', @(x) ismember(x, {'first','last','all'}));
addParameter(p, 'truncate_aget0', 'yes',  @(x) ismember(x, {'yes','no'}));
addParameter(p, 'extrap_years',   3, ...
    @(x) (isnumeric(x) && isscalar(x) && x > 0) || ...
         ((ischar(x) || isstring(x)) && any(strcmpi(string(x), "max_adtime"))));
addParameter(p, 'verbose',        true,   @(x) islogical(x));
addParameter(p, 'use_gmm',        false,  @(x) islogical(x) && isscalar(x));
addParameter(p, 'gmm_n_sd',       2,      @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'gmm_input',      'baseline', ...
                                          @(x) ismember(x, {'baseline','last','average','all'}));
addParameter(p, 'gmm_replicates', 5,      @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'save_boot_data',   true, @(x) islogical(x) && isscalar(x));
addParameter(p, 'save_boot_onsets', true, @(x) islogical(x) && isscalar(x));

parse(p, age, val, subid, dt, val0, maxi, B, varargin{:});
opts = p.Results;

% Resolve threshold mode: empty val0 implies use_gmm = true
if isempty(val0)
    opts.use_gmm = true;
end
if opts.use_gmm
    val0 = []; % blank out so any accidental use is caught
end

if opts.verbose
    if opts.use_gmm
        fprintf('Threshold mode: GMM-derived per replicate (mu_low + %g*sigma_low, input: %s)\n', ...
            opts.gmm_n_sd, opts.gmm_input);
    else
        fprintf('Threshold mode: fixed at val0 = %g\n', val0);
    end
end

% Force column vectors for safe concatenation throughout
age   = age(:);
val   = val(:);
subid = subid(:);

% Global value bounds (used to clamp noisy sparse values)
val_min = min(val);
val_max = max(val);

% Noise SD for sparse-bin subjects
sigma_sparse = opts.sigma_frac * std(val, 'omitnan');

% =========================================================================
% 1.  PRE-COMPUTE STRATIFICATION BINS
%     Each subject is assigned to one of n_bins equally-spaced bins based
%     on their mean biomarker value across all their observations.
%     Bins with <= sparse_thresh subjects are flagged as "sparse" and
%     receive noise injection rather than resampling, to avoid collapsing
%     the rate-vs-value curve in those regions.
% =========================================================================
subs = unique(subid);
n_subs = numel(subs);

% Compute per-subject mean value
sub_mean_val = zeros(n_subs, 1);
for i = 1:n_subs
    sub_mean_val(i) = mean(val(subid == subs(i)), 'omitnan');
end

% Assign each subject to a bin using equally-spaced edges
bin_edges = linspace(min(sub_mean_val), max(sub_mean_val), opts.n_bins + 1);
bin_edges(end) = bin_edges(end) + eps; % ensure max value falls in last bin
sub_bins = discretize(sub_mean_val, bin_edges); % integer 1..n_bins per subject

% Identify sparse bins and the subjects that belong to them
bin_counts   = accumarray(sub_bins, 1, [opts.n_bins, 1]);
is_sparse_bin = bin_counts <= opts.sparse_thresh;
sparse_sub_ids = subs(is_sparse_bin(sub_bins)); % original IDs of sparse subjects

if opts.verbose
    fprintf('Bootstrap setup: %d subjects | %d bins | %d sparse bins | %d sparse subjects\n', ...
        n_subs, opts.n_bins, sum(is_sparse_bin), numel(sparse_sub_ids));
end

% =========================================================================
% 2.  PRE-ALLOCATE OUTPUT CELL ARRAYS
%     Each successfully completed replicate writes its outputs into a cell
%     of these arrays; failed replicates leave that cell empty.
% =========================================================================
boot_tsila_list  = cell(B, 1);
boot_tdrs_list   = cell(B, 1);
boot_onsets_list = cell(B, 1);
boot_data_list   = cell(B, 1);
boot_gmm_list    = cell(B, 1); % per-replicate GMM parameter rows (only populated if use_gmm)

% Per-subject onset accumulator for the CI table. Built incrementally so
% the CI table remains correct even when save_boot_onsets = false (in
% which case boot_onsets_list is never populated and gets discarded).
%   ci_accum_ids   - column vector of unique original subject IDs seen
%   ci_accum_vals  - cell array same length as ci_accum_ids, each cell
%                    holding that subject's onset values across replicates
ci_accum_ids  = [];
ci_accum_vals = {};

% =========================================================================
% 3.  BOOTSTRAP LOOP
% =========================================================================
t_start = tic;

for b = 1:B

    % ------------------------------------------------------------------
    % 3a. STRATIFIED CLUSTER BOOTSTRAP
    %     For each bin, resample subjects with replacement (cluster
    %     bootstrap preserves each subject's full longitudinal trajectory).
    %     Sparse bins are left intact; their subjects will receive noise
    %     perturbation later instead of resampling.
    % ------------------------------------------------------------------
    boot_subs_orig = []; % original subids (may contain duplicates after resampling)

    for k = 1:opts.n_bins
        ids_in_bin = subs(sub_bins == k); % original IDs for this bin
        n_bin = numel(ids_in_bin);

        if n_bin > opts.sparse_thresh
            % Resample with replacement - standard bootstrap
            sampled = ids_in_bin(randi(n_bin, n_bin, 1));
            boot_subs_orig = [boot_subs_orig; sampled(:)]; %#ok<AGROW>
        else
            % Keep sparse subjects as-is (noise added below)
            boot_subs_orig = [boot_subs_orig; ids_in_bin(:)]; %#ok<AGROW>
        end
    end

    % ------------------------------------------------------------------
    % 3b. BUILD BOOTSTRAP DATASET
    %     Because the same subject may appear multiple times after
    %     resampling, each copy receives a unique integer subid for SILA
    %     (SILA requires unique identifiers per trajectory). The original
    %     ID is preserved in orig_subid for later matching.
    % ------------------------------------------------------------------
    n_boot_subs = numel(boot_subs_orig);
    df_b_age      = [];
    df_b_val      = [];
    df_b_subid    = []; % unique IDs for SILA
    df_b_origid   = []; % original IDs for CI aggregation

    for i = 1:n_boot_subs
        sid    = boot_subs_orig(i);
        idx    = (subid == sid);
        n_obs  = sum(idx);

        df_b_age    = [df_b_age;    age(idx)];                     %#ok<AGROW>
        df_b_val    = [df_b_val;    val(idx)];                     %#ok<AGROW>
        df_b_subid  = [df_b_subid;  repmat(i, n_obs, 1)];         %#ok<AGROW> unique integer ID
        df_b_origid = [df_b_origid; repmat(sid, n_obs, 1)];       %#ok<AGROW>
    end

    % Store raw bootstrap data (before noise, before SILA filtering)
    if opts.save_boot_data
        T_data            = table();
        T_data.orig_subid = df_b_origid;
        T_data.age        = df_b_age;
        T_data.val        = df_b_val;
        T_data.bootstrap  = repmat(b, numel(df_b_age), 1);
        boot_data_list{b} = T_data;
    end

    % ------------------------------------------------------------------
    % 3c. ADD GAUSSIAN NOISE TO SPARSE-BIN SUBJECTS
    %     Small perturbations (5% of global SD) are added to sparse
    %     subjects to prevent LOESS instability caused by repeated
    %     identical values. Values are clamped to the observed range to
    %     respect biological bounds. A tiny universal jitter (1e-6 SD)
    %     is applied to all observations for LOESS numerical stability.
    % ------------------------------------------------------------------
    is_sparse_obs = ismember(df_b_origid, sparse_sub_ids);
    noise         = zeros(numel(df_b_val), 1);
    noise(is_sparse_obs) = randn(sum(is_sparse_obs), 1) * sigma_sparse;
    df_b_val_noisy = df_b_val + noise;

    % Clamp to observed value range
    df_b_val_noisy = max(df_b_val_noisy, val_min);
    df_b_val_noisy = min(df_b_val_noisy, val_max);

    % Tiny universal jitter for LOESS stability
    df_b_val_noisy = df_b_val_noisy + randn(numel(df_b_val_noisy), 1) * 1e-6;

    % ------------------------------------------------------------------
    % 3d. RESTRICT TO SUBJECTS WITH > 1 OBSERVATION
    %     SILA/ILLA compute within-person slopes and will skip single-
    %     timepoint subjects internally, but pre-filtering keeps the
    %     model training set clean and avoids unnecessary warnings.
    %     Skip this replicate entirely if fewer than 2 multi-obs subjects
    %     remain (SILA cannot fit without variance in longitudinal data).
    % ------------------------------------------------------------------
    obs_counts      = accumarray(df_b_subid, 1);
    multi_obs_mask  = obs_counts(df_b_subid) > 1;

    age_sila   = df_b_age(multi_obs_mask);
    val_sila   = df_b_val_noisy(multi_obs_mask);
    subid_sila = df_b_subid(multi_obs_mask);

    n_multi_subs = numel(unique(subid_sila));
    if n_multi_subs < 2
        if opts.verbose
            fprintf('  Replicate %3d: skipped (only %d multi-obs subject(s))\n', b, n_multi_subs);
        end
        continue
    end

    % ------------------------------------------------------------------
    % 3d-bis. DERIVE PER-REPLICATE THRESHOLD VIA GMM (optional)
    %     If use_gmm is true, fit a 2-component Gaussian mixture model
    %     to the bootstrap data and place the threshold at
    %     mu_low + n_sd * sigma_low. The lower component is identified
    %     by smaller mean; for typical biomarker distributions it is
    %     also the larger-mixing-proportion component (we record this
    %     as 'low_is_larger' for sanity checking). All GMM parameters
    %     are stored for the per-replicate output table.
    %
    %     We fit on the post-noise/clamped values so the threshold and
    %     SILA model are derived from a self-consistent dataset.
    % ------------------------------------------------------------------
    if opts.use_gmm
        try
            gmm_row = fit_gmm_threshold(df_b_origid, df_b_age, df_b_val_noisy, opts);
        catch ME
            if opts.verbose
                fprintf('  Replicate %3d: GMM fit failed (%s), skipping.\n', b, ME.message);
            end
            continue
        end

        if isnan(gmm_row.threshold)
            if opts.verbose
                fprintf('  Replicate %3d: GMM threshold is NaN, skipping.\n', b);
            end
            continue
        end

        gmm_row.bootstrap = b;
        T_gmm = struct2table(gmm_row, 'AsArray', true);
        % Move bootstrap to first column for readability
        T_gmm = movevars(T_gmm, 'bootstrap', 'Before', 1);
        boot_gmm_list{b}  = T_gmm;
        val0_b            = gmm_row.threshold;
    else
        val0_b = val0;
    end

    % ------------------------------------------------------------------
    % 3e. FIT SILA
    %     SILA.m optimises the LOESS smoothing kernel unless the user
    %     provides a fixed 'sk'. Errors are caught gracefully and the
    %     replicate is skipped rather than crashing the whole loop.
    % ------------------------------------------------------------------
    try
        if isempty(opts.sk)
            [tsila_b, tdrs_b] = SILA(age_sila, val_sila, subid_sila, dt, val0_b, maxi);
        else
            [tsila_b, tdrs_b] = SILA(age_sila, val_sila, subid_sila, dt, val0_b, maxi, opts.sk);
        end
    catch ME
        if opts.verbose
            fprintf('  Replicate %3d: SILA failed (%s), skipping.\n', b, ME.message);
        end
        continue
    end

    % Tag replicate number and store
    tsila_b.bootstrap = repmat(b, height(tsila_b), 1);
    tdrs_b.bootstrap  = repmat(b, height(tdrs_b),  1);
    boot_tsila_list{b} = tsila_b;
    boot_tdrs_list{b}  = tdrs_b;

    % ------------------------------------------------------------------
    % 3e-bis. RESOLVE THE PER-REPLICATE EXTRAPOLATION WINDOW
    %     A numeric 'extrap_years' is used unchanged for every replicate.
    %     The string 'max_adtime' instead sets the window to this
    %     replicate's full modelled time span, max(tsila_b.adtime),
    %     reproducing sila_final_full_pooled_single.m where the single
    %     fit uses extrap_years = max(tsila.adtime).
    % ------------------------------------------------------------------
    if (ischar(opts.extrap_years) || isstring(opts.extrap_years)) ...
            && strcmpi(string(opts.extrap_years), "max_adtime")
        extyrs_b = max(tsila_b.adtime);
    else
        extyrs_b = opts.extrap_years;
    end

    % ------------------------------------------------------------------
    % 3f. ESTIMATE SUBJECT-LEVEL ONSET AGES
    %     SILA_estimate is called on the FULL bootstrap dataset (including
    %     single-timepoint subjects) so that all subjects receive an onset
    %     estimate, not just those used to train the model.
    %
    %     We use the noisy values here (df_b_val_noisy), consistent with
    %     the fitted model. The original IDs are recovered via the
    %     df_b_origid lookup so CIs are aggregated per real participant.
    % ------------------------------------------------------------------
    try
        onset_b = SILA_estimate(tsila_b, df_b_age, df_b_val_noisy, df_b_subid, ...
            'align_event',    opts.align_event, ...
            'truncate_aget0', opts.truncate_aget0, ...
            'extrap_years',   extyrs_b);
    catch ME
        if opts.verbose
            fprintf('  Replicate %3d: SILA_estimate failed (%s), skipping.\n', b, ME.message);
        end
        continue
    end

    % Map unique bootstrap subid -> original subid
    [~, ia, ~]    = unique(df_b_subid);
    id_map        = [df_b_subid(ia), df_b_origid(ia)]; % [boot_id, orig_id]
    [~, loc]      = ismember(onset_b.subid, id_map(:,1));
    orig_ids_mapped = id_map(loc, 2);

    T_onset              = table();
    T_onset.orig_subid   = orig_ids_mapped;
    T_onset.estaget0     = onset_b.estaget0;
    T_onset.bootstrap    = repmat(b, height(onset_b), 1);

    % Always feed the running CI accumulator so ci_table remains correct
    % regardless of whether per-replicate onset rows are kept.
    [ci_accum_ids, ci_accum_vals] = accumulate_onsets( ...
        ci_accum_ids, ci_accum_vals, T_onset.orig_subid, T_onset.estaget0);

    if opts.save_boot_onsets
        boot_onsets_list{b} = T_onset;
    end

    if opts.verbose && mod(b, 10) == 0
        elapsed = toc(t_start);
        fprintf('  Replicate %3d / %d complete  (%.1f s elapsed)\n', b, B, elapsed);
    end
end % for b

total_time = toc(t_start);
if opts.verbose
    n_success = sum(~cellfun(@isempty, boot_tsila_list));
    fprintf('\nBootstrap complete: %d / %d replicates succeeded in %.1f s\n', ...
        n_success, B, total_time);
end

% =========================================================================
% 4.  COMBINE REPLICATE OUTPUTS 
%     Empty cells (failed/skipped replicates) are dropped before stacking.
% =========================================================================
boot_tsila  = vertcat_nonempty(boot_tsila_list);
boot_tdrs   = vertcat_nonempty(boot_tdrs_list);
boot_onsets = vertcat_nonempty(boot_onsets_list);
boot_data   = vertcat_nonempty(boot_data_list);
boot_gmm    = vertcat_nonempty(boot_gmm_list);

% Append original (non-bootstrap) data as reference replicate
if opts.save_boot_data
    T_orig            = table();
    T_orig.orig_subid = subid;
    T_orig.age        = age;
    T_orig.val        = val;
    T_orig.bootstrap  = zeros(numel(age), 1); % 0 = original
    boot_data         = [T_orig; boot_data];
end

% =========================================================================
% 5.  CONFIDENCE INTERVAL SUMMARY TABLE
%     For each original subject, summarise the distribution of estaget0
%     across all successful replicates to produce a 95% bootstrap CI.
%     Also records the number of observed timepoints (n_obs) per subject
%     since CI width is expected to decrease as n_obs increases.
%
%     Built from the in-loop accumulator (ci_accum_ids / ci_accum_vals)
%     so that the table is correct whether or not boot_onsets was kept.
% =========================================================================
n_orig = numel(ci_accum_ids);

ci_orig_subid = zeros(n_orig, 1);
ci_n_obs      = zeros(n_orig, 1);
ci_mean       = zeros(n_orig, 1);
ci_median     = zeros(n_orig, 1);
ci_lower      = zeros(n_orig, 1);
ci_upper      = zeros(n_orig, 1);
ci_length_col = zeros(n_orig, 1);

for i = 1:n_orig
    sid        = ci_accum_ids(i);
    onset_vals = ci_accum_vals{i};

    ci_orig_subid(i) = sid;
    ci_n_obs(i)      = sum(subid == sid);          % observed timepoints in original data
    ci_mean(i)       = mean(onset_vals,   'omitnan');
    ci_median(i)     = median(onset_vals, 'omitnan');
    ci_lower(i)      = quantile(onset_vals, 0.025);
    ci_upper(i)      = quantile(onset_vals, 0.975);
    ci_length_col(i) = ci_upper(i) - ci_lower(i);
end

ci_table = table(ci_orig_subid, ci_n_obs, ci_mean, ci_median, ci_lower, ci_upper, ci_length_col, ...
    'VariableNames', {'orig_subid','n_obs','mean','median','lower','upper','ci_length'});

end % main function


% =========================================================================
% LOCAL HELPER: vertcat tables from cell array, ignoring empty cells
% =========================================================================
function T = vertcat_nonempty(C)
    C = C(~cellfun(@isempty, C));
    if isempty(C)
        T = table();
    else
        T = vertcat(C{:});
    end
end

% =========================================================================
% LOCAL HELPER: accumulate per-subject onset values across replicates
%
%   Used to build the CI table without retaining the full boot_onsets
%   table in memory. Each call appends one replicate's onset rows to
%   the running per-subject store.
%
%   Inputs/outputs
%     ids   - column vector of unique original subject IDs seen so far
%     vals  - cell array of length numel(ids), each cell a column
%             vector of that subject's onset values across all replicates
%             processed so far
%     new_ids   - column vector of original subject IDs from this replicate
%                 (may contain duplicates if a subject was resampled
%                 multiple times within the replicate)
%     new_vals  - corresponding column vector of onset estimates
% =========================================================================
function [ids, vals] = accumulate_onsets(ids, vals, new_ids, new_vals)
    [unique_new, ~, group_idx] = unique(new_ids);
    for k = 1:numel(unique_new)
        sid       = unique_new(k);
        sid_vals  = new_vals(group_idx == k);
        % Find this subject's slot in the running store; create if new
        loc = find(ids == sid, 1, 'first');
        if isempty(loc)
            ids(end+1, 1)  = sid;       %#ok<AGROW>
            vals{end+1, 1} = sid_vals(:); %#ok<AGROW>
        else
            vals{loc} = [vals{loc}; sid_vals(:)];
        end
    end
end

% =========================================================================
% LOCAL HELPER: fit a 2-component GMM and derive the threshold
%
%   Inputs
%     orig_subid  - original subject ID per observation (column vector)
%     age_obs     - age at each observation (column vector, same length)
%     val_obs     - observed (noisy) values (column vector, same length)
%     opts        - struct with fields gmm_input, gmm_n_sd, gmm_replicates
%
%   Output (struct with scalar fields, ready to feed struct2table):
%     mu_low, mu_high          - component means (low/high by mean)
%     sigma_low, sigma_high    - component SDs (sqrt of covariances)
%     weight_low, weight_high  - mixing proportions
%     threshold                - mu_low + n_sd * sigma_low
%     n_sd                     - the multiplier used (echo of opts.gmm_n_sd)
%     low_is_larger            - true if weight_low >= weight_high
%                                (i.e. the lower-mean component is also
%                                 the larger mixing-proportion component)
%     n_input                  - number of values fed into fitgmdist
%     converged                - logical flag from the fit
%     negloglik, aic, bic      - fit statistics
%     gmm_input                - cellstr echo of opts.gmm_input
% =========================================================================
function row = fit_gmm_threshold(orig_subid, age_obs, val_obs, opts)

    % Choose the per-subject reduction (or none) for the GMM input
    switch opts.gmm_input
        case 'baseline'
            % Earliest (lowest-age) visit per subject. If that visit's
            % value is NaN, fall back to the earliest non-NaN visit
            % rather than dropping the subject silently.
            x = per_subject_value(orig_subid, age_obs, val_obs, 'first');
        case 'last'
            % Latest (oldest-age) visit per subject, with the same
            % NaN-fallback logic in reverse.
            x = per_subject_value(orig_subid, age_obs, val_obs, 'last');
        case 'average'
            % Mean of all (non-NaN) observations per subject.
            uids = unique(orig_subid);
            x    = nan(numel(uids), 1);
            for i = 1:numel(uids)
                x(i) = mean(val_obs(orig_subid == uids(i)), 'omitnan');
            end
        case 'all'
            x = val_obs;
    end

    x = x(~isnan(x));
    x = x(:);

    if numel(x) < 4
        error('GMM needs at least 4 observations to fit 2 components (got %d)', numel(x));
    end

    % Fit 2-component GMM with multiple EM restarts for stability
    gm = fitgmdist(x, 2, ...
        'Replicates',     opts.gmm_replicates, ...
        'CovarianceType', 'diagonal', ...
        'RegularizationValue', 1e-6, ...
        'Options',        statset('MaxIter', 500));

    % Identify the lower-mean component
    mu = gm.mu(:);
    [mu_sorted, sort_idx] = sort(mu, 'ascend');
    low_idx  = sort_idx(1);
    high_idx = sort_idx(2);

    % Sigma extraction (diagonal covariance -> 1x1xK array)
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
    row.bootstrap     = NaN; % placeholder; caller fills this in
end

% =========================================================================
% LOCAL HELPER: pick first or last non-NaN value per subject by age
%
%   For each unique subject ID, sort that subject's observations by age
%   (ascending for 'first', descending for 'last') and return the first
%   non-NaN value. Subjects with all-NaN values yield NaN.
% =========================================================================
function x = per_subject_value(orig_subid, age_obs, val_obs, which_end)
    uids = unique(orig_subid);
    x    = nan(numel(uids), 1);
    switch which_end
        case 'first', sort_dir = 'ascend';
        case 'last',  sort_dir = 'descend';
    end
    for i = 1:numel(uids)
        mask        = orig_subid == uids(i);
        ages_i      = age_obs(mask);
        vals_i      = val_obs(mask);
        [~, ord]    = sort(ages_i, sort_dir);
        vals_sorted = vals_i(ord);
        idx_valid   = find(~isnan(vals_sorted), 1, 'first');
        if ~isempty(idx_valid)
            x(i) = vals_sorted(idx_valid);
        end
    end
end
