function [boot_onsets, boot_diffs, diff_summary, boot_tsila, boot_tdrs, boot_gmm, meta] = ...
    SILA_strata_hybrid_bootstrap(age, val, subid, strata, dt, val0, maxi, B, varargin)
% SILA_STRATA_HYBRID_BOOTSTRAP  Paired pooled-vs-stratified SILA bootstrap
%
%   [boot_onsets, boot_diffs, diff_summary, boot_tsila, boot_tdrs, boot_gmm, meta] = ...
%       SILA_strata_hybrid_bootstrap(age, val, subid, strata, dt, val0, maxi, B)
%
%   Runs B bootstrap replicates designed to test whether individual SILA
%   onset-age estimates change MATERIALLY when a single pooled model is
%   replaced by models fit separately within levels of a stratifying
%   variable (cohort, tracer, sex, APOE e4, age quantile, education
%   quantile, etc.).
%
%   The procedure differs structurally from SILA_hybrid_bootstrap /
%   SILA_GMM_hybrid_bootstrap_light. The crucial change is that resampling
%   happens ONCE per replicate on the full dataset, and the SAME resampled
%   set of subjects feeds BOTH the pooled fit and every stratum-specific
%   fit. This makes the pooled-vs-stratified onset difference a PAIRED
%   quantity within each replicate: shared resampling noise differences out
%   and the residual reflects the model-structure effect itself.
%
%   For each replicate b:
%     1. Cluster-resample subjects WITH replacement from the full dataset
%        (each subject's whole longitudinal trajectory is kept together).
%        Resampling can optionally be stratified by `strata` so each
%        level's subject count is preserved across replicates.
%     2. Fit ONE pooled SILA model on the entire resample.
%     3. For each level L of `strata`, fit a SILA model using ONLY the
%        resampled subjects in level L.
%     4. Produce onset estimates for EVERY resampled subject under the
%        pooled model AND under the stratified model appropriate to that
%        subject's own stratum level.
%     5. Record the within-replicate paired difference
%        (stratified - pooled) for every subject.
%
%   Value-binning, sparse-stratum flagging, and Gaussian noise injection
%   are performed AFTER both the resample and the stratum split, and are
%   recomputed independently for the pooled set and for each stratum
%   subset. This is deliberate: a biomarker-value region that is dense in
%   the pooled data can become sparse once you condition on a stratum, so
%   the sparse structure must be evaluated on exactly the subjects feeding
%   each individual fit, not inherited from the full sample.
%
%   THRESHOLD HANDLING
%   -----------------------------------------------------------------------
%   With a fixed scalar val0, every fit (pooled and stratified) uses the
%   same threshold. With GMM-derived thresholds, the default behaviour
%   ('gmm_threshold_scope' = 'pooled') derives ONE threshold from the
%   pooled resample and reuses it for the stratified fits, so that a
%   pooled-vs-stratified onset difference reflects only the model SHAPE
%   and not a shifted t = 0 definition. Set 'gmm_threshold_scope' to
%   'stratum' to instead let each stratum fit its own GMM threshold (the
%   comparison then confounds shape and threshold; use with care).
%
%   INPUT ARGUMENTS
%   -----------------------------------------------------------------------
%   age     - numeric vector: age at each observation (tall format)
%   val     - numeric vector: biomarker value at each observation
%   subid   - numeric vector: subject identifier for each observation
%   strata  - stratifying variable, one entry per observation. May be a
%             numeric vector, a cellstr, a string array, or categorical.
%             Must be constant within a subject (checked); the per-subject
%             value is used. Use [] to disable stratified resampling while
%             still requiring a strata column for the model split (a strata
%             of all-ones with one level reduces this to pooled-only).
%   dt      - scalar: Euler integration step size in years (e.g. 0.25)
%   val0    - scalar biomarker positivity threshold (defines t = 0), OR
%             [] to derive a threshold per replicate via GMM (equivalent
%             to setting 'use_gmm' true).
%   maxi    - scalar: maximum integration iterations (e.g. 100-200)
%   B       - scalar: number of bootstrap replicates (e.g. 100-1000)
%
%   OPTIONAL NAME-VALUE PAIRS
%   -----------------------------------------------------------------------
%   'stratified_resample'  - if true, resample subjects within each stratum
%                            level so level sizes are preserved every
%                            replicate. If false, resample subjects from
%                            the whole pool ignoring strata (level sizes
%                            then vary across replicates). Default: true.
%   'min_stratum_subjects' - a stratum level needs at least this many
%                            MULTI-observation subjects in a replicate to
%                            attempt a stratified fit; otherwise that
%                            level's subjects get pooled-only estimates
%                            this replicate (recorded, not silently lost).
%                            Default: 8.
%   'n_bins'        - number of value bins for sparse detection (default: 10)
%   'sparse_thresh' - max subjects per value bin before it is treated as
%                     sparse (noise-injected not resampled). Default: 2.
%   'sigma_frac'    - sparse noise SD as a fraction of that fit's value SD.
%                     Default: 0.05. Computed per fit, not globally.
%   'sk'            - fixed LOESS smoothing kernel for SILA (default: auto)
%   'align_event'   - SILA_estimate alignment: 'first','last','all' (def 'last')
%   'truncate_aget0'- SILA_estimate truncation: 'yes'/'no' (default 'yes')
%   'extrap_years'  - numeric: number of years used to fit the linear model
%                     that extrapolates beyond the modeled curve in
%                     SILA_estimate (default 3). Applied identically to the
%                     pooled and stratified fits in every replicate.
%   'use_gmm'       - derive threshold via 2-component GMM (default false;
%                     auto-true when val0 is empty)
%   'gmm_threshold_scope' - 'pooled' (one GMM threshold from the pooled
%                     resample, reused by stratified fits) or 'stratum'
%                     (each fit derives its own). Default: 'pooled'.
%   'gmm_n_sd'      - SDs above lower-component mean for GMM threshold (def 2)
%   'gmm_input'     - 'baseline'|'last'|'average'|'all' (default 'baseline')
%   'gmm_replicates'- EM restarts inside fitgmdist (default 5)
%   'save_boot_tsila' - keep per-replicate value-vs-time curves (boot_tsila)
%                     AND per-replicate discrete rate-sampling tables
%                     (boot_tdrs) for pooled and stratified models
%                     (default true). Set false for large B to save memory.
%   'verbose'       - print progress (default true)
%
%   SHARED-RESAMPLE OPTIONS (for comparing processing methods replicate-by-
%   replicate; see sila_studycomp_strata_shared_bootstrap_cohort_tracer_trunc.m)
%   'boot_ids'      - B x 1 cell; cell b holds the ORIGINAL subject ids drawn
%                     (with replacement) for replicate b. When supplied, the
%                     internal resampling step is skipped and these ids are
%                     used instead, so several calls (e.g. one per processing
%                     method) can share exactly the same participant draws.
%                     Default {} (resample internally, as before).
%   'rep_seed_base' - if set, the RNG is reset to rep_seed_base + b at the
%                     start of replicate b. All noise draws for that replicate
%                     are then taken from fixed per-(copy, scan) normal
%                     deviates, so calls with the same rep_seed_base and the
%                     same boot_ids receive identical noise deviates for the
%                     same scans. Default [] (no per-replicate reseeding).
%   'max_scans'     - columns of the per-replicate deviate matrices; must be
%                     >= the maximum number of scans for any subject and must
%                     be identical across calls that share noise. Default 50.
%
%   OUTPUT ARGUMENTS
%   -----------------------------------------------------------------------
%   boot_onsets  - table: one row per (subject, replicate). Columns:
%                  bootstrap, orig_subid, stratum (the subject's level),
%                  estaget0_pooled, estaget0_strat, diff (= strat - pooled),
%                  strat_fit_ok (true if a stratified model was available
%                  for that subject this replicate).
%   boot_diffs   - table: same rows as boot_onsets restricted to
%                  strat_fit_ok == true, i.e. the usable paired sample.
%   diff_summary - table: per-subject summary of the paired difference
%                  across replicates. Columns: orig_subid, stratum, n_obs,
%                  n_rep_paired, mean_pooled, mean_strat, mean_diff,
%                  median_diff, sd_diff, diff_lo (2.5%), diff_hi (97.5%),
%                  p_two_sided (bootstrap p for H0: diff = 0, via the
%                  proportion of replicates on the minority side of 0,
%                  doubled and capped at 1), materially_different
%                  (true if the 95% interval excludes 0).
%   boot_tsila   - table: stacked SILA curves. Columns include adtime, val,
%                  bootstrap, model ('pooled' or the stratum level), plus
%                  the native tsila columns. Empty if save_boot_tsila false.
%   boot_tdrs    - table: stacked discrete rate-sampling tables (one per fit).
%                  Columns include val, rate, ratestd, npos, tot, ci, skern,
%                  bootstrap, model ('pooled' or the stratum level). Saved
%                  under the same save_boot_tsila switch as boot_tsila;
%                  empty if save_boot_tsila false.
%   boot_gmm     - table: per (replicate, model) GMM parameters when GMM
%                  thresholds are used; empty otherwise.
%   meta         - struct: run configuration and per-replicate bookkeeping
%                  (levels, success counts, options echoed back).
%
%   EXAMPLE
%   -----------------------------------------------------------------------
%   % Does sex stratification materially move individual onset estimates?
%   [bo, bd, ds] = SILA_strata_hybrid_bootstrap( ...
%       t.age, t.val, t.subid, t.sex, 0.25, 20, 200, 500);
%
%   % Subjects whose 95% paired-difference interval excludes zero:
%   moved = ds(ds.materially_different, :);
%
%   SEE ALSO: SILA, ILLA, SILA_estimate, SILA_hybrid_bootstrap, fitgmdist

% =========================================================================
% 0.  PARSE INPUTS
% =========================================================================
p = inputParser();
addRequired(p, 'age',    @(x) isnumeric(x) && isvector(x));
addRequired(p, 'val',    @(x) isnumeric(x) && isvector(x));
addRequired(p, 'subid',  @(x) isnumeric(x) && isvector(x));
addRequired(p, 'strata');  % validated below (mixed types allowed)
addRequired(p, 'dt',     @(x) isnumeric(x) && isscalar(x));
addRequired(p, 'val0',   @(x) isnumeric(x) && (isempty(x) || isscalar(x)));
addRequired(p, 'maxi',   @(x) isnumeric(x) && isscalar(x));
addRequired(p, 'B',      @(x) isnumeric(x) && isscalar(x));

addParameter(p, 'stratified_resample',  true,  @(x) islogical(x) && isscalar(x));
addParameter(p, 'min_stratum_subjects', 8,     @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'n_bins',         10,     @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'sparse_thresh',  2,      @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'sigma_frac',     0.05,   @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'sk',             [],     @(x) isnumeric(x));
addParameter(p, 'align_event',    'last', @(x) ismember(x, {'first','last','all'}));
addParameter(p, 'truncate_aget0', 'yes',  @(x) ismember(x, {'yes','no'}));
addParameter(p, 'extrap_years',   3,      @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'use_gmm',        false,  @(x) islogical(x) && isscalar(x));
addParameter(p, 'gmm_threshold_scope', 'pooled', ...
                                          @(x) ismember(x, {'pooled','stratum'}));
addParameter(p, 'gmm_n_sd',       2,      @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'gmm_input',      'baseline', ...
                                          @(x) ismember(x, {'baseline','last','average','all'}));
addParameter(p, 'gmm_replicates', 5,      @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'save_boot_tsila', true,  @(x) islogical(x) && isscalar(x));
addParameter(p, 'verbose',        true,   @(x) islogical(x) && isscalar(x));
addParameter(p, 'boot_ids',       {},     @iscell);
addParameter(p, 'rep_seed_base',  [],     @(x) isempty(x) || (isnumeric(x) && isscalar(x)));
addParameter(p, 'max_scans',      50,     @(x) isnumeric(x) && isscalar(x) && x >= 1);

parse(p, age, val, subid, strata, dt, val0, maxi, B, varargin{:});
opts = p.Results;

if isempty(val0)
    opts.use_gmm = true;
end
if opts.use_gmm
    val0 = [];
end

age   = age(:);
val   = val(:);
subid = subid(:);

% ---- Normalise strata to a categorical column, one entry per obs --------
strata = strata(:);
if isnumeric(strata) || islogical(strata)
    strata_cat = categorical(strata);
elseif iscellstr(strata) || isstring(strata) || ischar(strata)
    strata_cat = categorical(cellstr(strata));
elseif iscategorical(strata)
    strata_cat = removecats(strata);
else
    error('strata must be numeric, logical, char/string/cellstr, or categorical.');
end
if numel(strata_cat) ~= numel(subid)
    error('strata must have one entry per observation (length %d expected, got %d).', ...
        numel(subid), numel(strata_cat));
end

% =========================================================================
% 1.  PER-SUBJECT BOOKKEEPING (strata constant within subject)
% =========================================================================
subs   = unique(subid);
n_subs = numel(subs);

sub_stratum = categorical(strings(n_subs, 1));
for i = 1:n_subs
    si = (subid == subs(i));
    lv = unique(strata_cat(si));
    if numel(lv) ~= 1
        error('Subject %g has %d distinct strata values; strata must be constant within a subject.', ...
            subs(i), numel(lv));
    end
    sub_stratum(i) = lv;
end

levels   = categories(removecats(sub_stratum));
n_levels = numel(levels);

% Map subject -> stratum level index for fast lookup
[~, sub_level_idx] = ismember(sub_stratum, categorical(levels));

if opts.verbose
    fprintf('Strata bootstrap: %d subjects | %d stratum level(s): %s\n', ...
        n_subs, n_levels, strjoin(levels(:)', ', '));
    if opts.use_gmm
        fprintf('Threshold: GMM (%s scope, mu_low + %g*sigma_low, input: %s)\n', ...
            opts.gmm_threshold_scope, opts.gmm_n_sd, opts.gmm_input);
    else
        fprintf('Threshold: fixed val0 = %g (shared by pooled and stratified fits)\n', val0);
    end
    if opts.stratified_resample
        fprintf('Resampling: stratified within levels (level sizes preserved)\n');
    else
        fprintf('Resampling: pooled (level sizes vary across replicates)\n');
    end
end

% Precompute n_obs in the ORIGINAL data per subject (for diff_summary)
orig_n_obs = arrayfun(@(s) sum(subid == s), subs);

if max(orig_n_obs) > opts.max_scans
    error('A subject has %d scans but max_scans = %d; increase max_scans (identically for all calls).', ...
        max(orig_n_obs), opts.max_scans);
end

% ---- Validate externally supplied resamples ----------------------------
use_ext_ids = ~isempty(opts.boot_ids);
if use_ext_ids
    if numel(opts.boot_ids) ~= B
        error('boot_ids must have B = %d cells (got %d).', B, numel(opts.boot_ids));
    end
    all_ext = unique(vertcat(opts.boot_ids{:}));
    missing_ext = setdiff(all_ext, subs);
    if ~isempty(missing_ext)
        error(['%d subject id(s) in boot_ids are not present in this dataset ' ...
               '(first: %g). Shared resamples must be drawn from the subject ' ...
               'set common to every call.'], numel(missing_ext), missing_ext(1));
    end
    if opts.verbose
        fprintf('Resampling: using %d externally supplied (shared) resamples\n', B);
    end
end

% =========================================================================
% 2.  PRE-ALLOCATE
% =========================================================================
onset_rows_list = cell(B, 1);  % per-replicate (subject) onset rows
tsila_list      = cell(B, 1);  % per-replicate stacked curves (pooled+strata)
tdrs_list       = cell(B, 1);  % per-replicate stacked tdrs tables (pooled+strata)
gmm_list        = cell(B, 1);  % per-replicate GMM rows

rep_pooled_ok   = false(B, 1);
rep_level_ok    = false(B, n_levels);

% =========================================================================
% 3.  BOOTSTRAP LOOP
% =========================================================================
t_start = tic;

for b = 1:B

    % ------------------------------------------------------------------
    % 3a. CLUSTER RESAMPLE (subjects, with replacement) - ONCE on the
    %     full dataset. Optionally stratified so each level keeps its
    %     subject count. The SAME resample feeds the pooled fit and every
    %     stratified fit, which is what makes the comparison paired.
    % ------------------------------------------------------------------
    if ~isempty(opts.rep_seed_base)
        % Per-replicate reseed: identical draws for replicate b in every
        % call that shares rep_seed_base, independent of worker/job order.
        rng(opts.rep_seed_base + b, 'twister');
    end

    if use_ext_ids
        boot_orig = opts.boot_ids{b};
    elseif opts.stratified_resample
        boot_orig = [];
        for L = 1:n_levels
            ids_L = subs(sub_level_idx == L);
            nL    = numel(ids_L);
            if nL == 0, continue; end
            boot_orig = [boot_orig; ids_L(randi(nL, nL, 1))]; %#ok<AGROW>
        end
    else
        boot_orig = subs(randi(n_subs, n_subs, 1));
    end
    boot_orig = boot_orig(:);

    % Fixed normal deviates for this replicate, indexed by (resampled copy
    % i, scan rank k by age). Noise for a given scan of a given copy is then
    % the same in every call sharing rep_seed_base and boot_ids, regardless
    % of how many other values are flagged sparse in that call's data.
    Zs = randn(numel(boot_orig), opts.max_scans);   % sparse-noise deviates
    Zj = randn(numel(boot_orig), opts.max_scans);   % tie-break jitter deviates

    % ------------------------------------------------------------------
    % 3b. EXPAND TO OBSERVATION-LEVEL ARRAYS WITH UNIQUE COPY IDs
    %     A subject resampled k times becomes k trajectories, each with a
    %     unique integer id for SILA but a shared orig_subid and stratum.
    % ------------------------------------------------------------------
    nb = numel(boot_orig);
    bd_age = []; bd_val = []; bd_uid = []; bd_oid = []; bd_lvl = [];
    bd_zs  = []; bd_zj  = [];
    for i = 1:nb
        sid  = boot_orig(i);
        idx  = find(subid == sid);
        [~, ord] = sort(age(idx));          % scan rank by age -> deviate column
        idx  = idx(ord);
        no   = numel(idx);
        bd_age = [bd_age; age(idx)];                         %#ok<AGROW>
        bd_val = [bd_val; val(idx)];                         %#ok<AGROW>
        bd_uid = [bd_uid; repmat(i, no, 1)];                 %#ok<AGROW>
        bd_oid = [bd_oid; repmat(sid, no, 1)];               %#ok<AGROW>
        bd_lvl = [bd_lvl; repmat(sub_level_idx(subs == sid), no, 1)]; %#ok<AGROW>
        bd_zs  = [bd_zs;  Zs(i, 1:no)'];                     %#ok<AGROW>
        bd_zj  = [bd_zj;  Zj(i, 1:no)'];                     %#ok<AGROW>
    end

    % ------------------------------------------------------------------
    % 3c. POOLED FIT
    %     Sparse detection + noise + SILA fit + onset estimation are all
    %     encapsulated in fit_one_block, computed on THIS subject set.
    % ------------------------------------------------------------------
    if opts.use_gmm
        gmm_fixed_thr = [];               % pooled always derives its own
    else
        gmm_fixed_thr = val0;
    end

    [pooled, gmm_pooled] = fit_one_block( ...
        bd_age, bd_val, bd_uid, bd_oid, dt, maxi, opts, ...
        opts.use_gmm, gmm_fixed_thr, bd_zs, bd_zj);

    if isempty(pooled)
        if opts.verbose
            fprintf('  Rep %3d: pooled fit failed/insufficient, replicate skipped.\n', b);
        end
        continue
    end
    rep_pooled_ok(b) = true;

    % Threshold to hand to stratified fits when GMM + pooled scope
    if opts.use_gmm && strcmp(opts.gmm_threshold_scope, 'pooled')
        strat_thr_mode  = false;          % fixed threshold for strata fits
        strat_thr_value = pooled.threshold_used;
    elseif opts.use_gmm
        strat_thr_mode  = true;           % each stratum fits its own GMM
        strat_thr_value = [];
    else
        strat_thr_mode  = false;
        strat_thr_value = val0;
    end

    % ------------------------------------------------------------------
    % 3d. STRATIFIED FITS  (one per level, same resample subset)
    % ------------------------------------------------------------------
    strat_onset_by_uid = containers.Map('KeyType','double','ValueType','double');
    level_curves = {};
    level_drs    = {};
    for L = 1:n_levels
        sel = (bd_lvl == L);
        if ~any(sel), continue; end

        % Need enough MULTI-obs subjects within this level's resample
        uid_L   = bd_uid(sel);
        u_uid   = unique(uid_L);
        n_multi = sum(arrayfun(@(u) sum(uid_L == u) > 1, u_uid));
        if n_multi < opts.min_stratum_subjects
            continue
        end

        [stratL, gmm_L] = fit_one_block( ...
            bd_age(sel), bd_val(sel), bd_uid(sel), bd_oid(sel), ...
            dt, maxi, opts, strat_thr_mode, strat_thr_value, ...
            bd_zs(sel), bd_zj(sel));

        if isempty(stratL)
            continue
        end
        rep_level_ok(b, L) = true;

        % Stash this level's per-trajectory onset keyed by unique id
        uids = stratL.uid;
        ests = stratL.estaget0;
        for j = 1:numel(uids)
            strat_onset_by_uid(uids(j)) = ests(j);
        end

        if opts.save_boot_tsila && ~isempty(stratL.tsila)
            c = stratL.tsila;
            c.bootstrap = repmat(b, height(c), 1);
            c.model     = repmat(string(levels{L}), height(c), 1);
            level_curves{end+1} = c; %#ok<AGROW>
        end
        if opts.save_boot_tsila && ~isempty(stratL.tdrs)
            d = stratL.tdrs;
            d.bootstrap = repmat(b, height(d), 1);
            d.model     = repmat(string(levels{L}), height(d), 1);
            level_drs{end+1} = d; %#ok<AGROW>
        end
        if opts.use_gmm && ~isempty(gmm_L)
            gmm_L.bootstrap = b;
            gmm_L.model     = string(levels{L});
            gmm_list{b} = [gmm_list{b}; struct2table(gmm_L,'AsArray',true)];
        end
    end

    % ------------------------------------------------------------------
    % 3e. ASSEMBLE PAIRED PER-SUBJECT ROWS FOR THIS REPLICATE
    %     Pooled onset is keyed by unique trajectory id; the stratified
    %     onset for the same trajectory is looked up from the map. We
    %     then collapse duplicate copies of an original subject by
    %     averaging (a subject resampled k times contributes one row,
    %     the mean of its k copies, so heavily-resampled subjects do not
    %     dominate the per-subject summary).
    % ------------------------------------------------------------------
    uid_all   = pooled.uid;
    pooled_es = pooled.estaget0;
    oid_all   = zeros(numel(uid_all), 1);
    lvl_all   = zeros(numel(uid_all), 1);
    for j = 1:numel(uid_all)
        first = find(bd_uid == uid_all(j), 1, 'first');
        oid_all(j) = bd_oid(first);
        lvl_all(j) = bd_lvl(first);
    end

    strat_es = nan(numel(uid_all), 1);
    for j = 1:numel(uid_all)
        if isKey(strat_onset_by_uid, uid_all(j))
            strat_es(j) = strat_onset_by_uid(uid_all(j));
        end
    end

    % Collapse to one row per original subject (mean over resampled copies)
    u_oid = unique(oid_all);
    nr    = numel(u_oid);
    R = table();
    R.bootstrap       = repmat(b, nr, 1);
    R.orig_subid      = u_oid(:);
    R.stratum         = categorical(strings(nr,1));
    R.estaget0_pooled = nan(nr,1);
    R.estaget0_strat  = nan(nr,1);
    R.diff            = nan(nr,1);
    R.strat_fit_ok    = false(nr,1);
    for r = 1:nr
        m = (oid_all == u_oid(r));
        R.stratum(r)         = categorical(levels(lvl_all(find(m,1,'first'))));
        R.estaget0_pooled(r) = mean(pooled_es(m), 'omitnan');
        sv                   = strat_es(m);
        if any(~isnan(sv))
            R.estaget0_strat(r) = mean(sv, 'omitnan');
            R.diff(r)           = R.estaget0_strat(r) - R.estaget0_pooled(r);
            R.strat_fit_ok(r)   = true;
        end
    end
    onset_rows_list{b} = R;

    % Stack curves (pooled + strata) for this replicate
    if opts.save_boot_tsila
        cc = {};
        if ~isempty(pooled.tsila)
            cp = pooled.tsila;
            cp.bootstrap = repmat(b, height(cp), 1);
            cp.model     = repmat("pooled", height(cp), 1);
            cc{end+1} = cp; %#ok<AGROW>
        end
        cc = [cc, level_curves]; %#ok<AGROW>
        if ~isempty(cc)
            tsila_list{b} = vertcat(cc{:});
        end

        dd = {};
        if ~isempty(pooled.tdrs)
            dp = pooled.tdrs;
            dp.bootstrap = repmat(b, height(dp), 1);
            dp.model     = repmat("pooled", height(dp), 1);
            dd{end+1} = dp; %#ok<AGROW>
        end
        dd = [dd, level_drs]; %#ok<AGROW>
        if ~isempty(dd)
            tdrs_list{b} = vertcat(dd{:});
        end
    end

    if opts.use_gmm && ~isempty(gmm_pooled)
        gmm_pooled.bootstrap = b;
        gmm_pooled.model     = "pooled";
        gmm_list{b} = [struct2table(gmm_pooled,'AsArray',true); gmm_list{b}];
    end

    if opts.verbose && mod(b, 10) == 0
        fprintf('  Rep %3d / %d done  (%.1f s)\n', b, B, toc(t_start));
    end
end % for b

if opts.verbose
    fprintf('\nBootstrap complete: %d / %d pooled fits succeeded in %.1f s\n', ...
        sum(rep_pooled_ok), B, toc(t_start));
end

% =========================================================================
% 4.  COMBINE
% =========================================================================
boot_onsets = vertcat_nonempty(onset_rows_list);
boot_tsila  = vertcat_nonempty(tsila_list);
boot_tdrs   = vertcat_nonempty(tdrs_list);
boot_gmm    = vertcat_nonempty(gmm_list);

if isempty(boot_onsets)
    boot_diffs   = boot_onsets;
    diff_summary = table();
    meta = pack_meta(opts, levels, rep_pooled_ok, rep_level_ok, B);
    warning('No successful replicates; returning empty results.');
    return
end

boot_diffs = boot_onsets(boot_onsets.strat_fit_ok, :);

% =========================================================================
% 5.  PER-SUBJECT PAIRED-DIFFERENCE SUMMARY
%     Bootstrap two-sided p-value: proportion of replicates whose paired
%     difference lies on the minority side of zero, doubled and capped at
%     1 (a standard bootstrap sign-based p). "materially_different" flags
%     subjects whose 95% percentile interval of the paired difference
%     excludes zero.
% =========================================================================
u_subs = unique(boot_diffs.orig_subid);
ns     = numel(u_subs);

ds_subid   = zeros(ns,1);
ds_stratum = categorical(strings(ns,1));
ds_nobs    = zeros(ns,1);
ds_nrep    = zeros(ns,1);
ds_mp      = zeros(ns,1);
ds_msd     = zeros(ns,1);
ds_md      = zeros(ns,1);
ds_medd    = zeros(ns,1);
ds_sdd     = zeros(ns,1);
ds_lo      = zeros(ns,1);
ds_hi      = zeros(ns,1);
ds_p       = zeros(ns,1);
ds_mat     = false(ns,1);

for i = 1:ns
    sid  = u_subs(i);
    m    = (boot_diffs.orig_subid == sid);
    dvals = boot_diffs.diff(m);
    dvals = dvals(~isnan(dvals));

    ds_subid(i)   = sid;
    ds_stratum(i) = boot_diffs.stratum(find(m,1,'first'));
    ds_nobs(i)    = orig_n_obs(subs == sid);
    ds_nrep(i)    = numel(dvals);
    ds_mp(i)      = mean(boot_diffs.estaget0_pooled(m), 'omitnan');
    ds_msd(i)     = mean(boot_diffs.estaget0_strat(m),  'omitnan');
    ds_md(i)      = mean(dvals);
    ds_medd(i)    = median(dvals);
    ds_sdd(i)     = std(dvals);

    if numel(dvals) >= 2
        ds_lo(i) = quantile(dvals, 0.025);
        ds_hi(i) = quantile(dvals, 0.975);
        frac_pos = mean(dvals > 0);
        frac_neg = mean(dvals < 0);
        ds_p(i)  = min(1, 2 * min(frac_pos, frac_neg));
        ds_mat(i) = (ds_lo(i) > 0) || (ds_hi(i) < 0);
    else
        ds_lo(i) = NaN; ds_hi(i) = NaN; ds_p(i) = NaN; ds_mat(i) = false;
    end
end

diff_summary = table(ds_subid, ds_stratum, ds_nobs, ds_nrep, ds_mp, ds_msd, ...
    ds_md, ds_medd, ds_sdd, ds_lo, ds_hi, ds_p, ds_mat, ...
    'VariableNames', {'orig_subid','stratum','n_obs','n_rep_paired', ...
    'mean_pooled','mean_strat','mean_diff','median_diff','sd_diff', ...
    'diff_lo','diff_hi','p_two_sided','materially_different'});

meta = pack_meta(opts, levels, rep_pooled_ok, rep_level_ok, B);

if opts.verbose
    nmat = sum(diff_summary.materially_different);
    fprintf(['Paired summary: %d subjects with >=2 paired replicates | ', ...
             '%d (%.1f%%) materially different (95%% CI excludes 0)\n'], ...
        ns, nmat, 100*nmat/max(ns,1));
end

end % ===================== MAIN FUNCTION END =============================


% =========================================================================
% LOCAL: fit one block (pooled OR a single stratum subset)
%
%   Encapsulates everything that must be recomputed independently per
%   fit: per-subject value binning, sparse-bin flagging, Gaussian noise
%   injection, optional GMM threshold, the SILA fit, and onset estimation
%   on the full block (so single-visit subjects still get an estimate).
%
%   Inputs are observation-level arrays already restricted to the block.
%   uid is the unique per-trajectory integer id; oid is original subject.
%
%   use_gmm_here : if true, derive threshold via GMM on this block.
%   thr_fixed    : threshold to use when use_gmm_here is false (scalar);
%                  ignored when use_gmm_here is true.
%
%   Returns out = [] on any failure (caller skips). On success, out is a
%   struct with: uid, estaget0 (per trajectory), tsila (table or []),
%   threshold_used (scalar). gmm_row is a struct or [].
% =========================================================================
function [out, gmm_row] = fit_one_block(a, v, uid, oid, dt, maxi, opts, ...
                                        use_gmm_here, thr_fixed, zs, zj)
out = []; gmm_row = [];

a = a(:); v = v(:); uid = uid(:); oid = oid(:);

% Pre-drawn deviates (shared-noise mode). Fall back to fresh draws if the
% caller did not supply them (original behaviour).
if nargin < 10 || isempty(zs), zs = randn(numel(v), 1); end
if nargin < 11 || isempty(zj), zj = randn(numel(v), 1); end
zs = zs(:); zj = zj(:);

% ---- Per-subject mean within this block -> value bins for sparseness ----
u_oid = unique(oid);
nU    = numel(u_oid);
if nU < 2
    return
end
mean_v = arrayfun(@(s) mean(v(oid == s), 'omitnan'), u_oid);

vmin = min(v); vmax = max(v);
edges = linspace(min(mean_v), max(mean_v), opts.n_bins + 1);
if edges(1) == edges(end)
    % Degenerate (all equal means) - everyone in one bin, none sparse
    sub_bin = ones(nU,1);
else
    edges(end) = edges(end) + eps;
    sub_bin = discretize(mean_v, edges);
end
bin_n   = accumarray(sub_bin, 1, [max(sub_bin), 1]);
sparse_bin = bin_n <= opts.sparse_thresh;
sparse_oid = u_oid(sparse_bin(sub_bin));

% ---- Noise injection (sparse subjects) + universal jitter --------------
sig = opts.sigma_frac * std(v, 'omitnan');
is_sparse_obs = ismember(oid, sparse_oid);
vv = v;
vv(is_sparse_obs) = vv(is_sparse_obs) + zs(is_sparse_obs) * sig;
vv = min(max(vv, vmin), vmax);
vv = vv + zj * 1e-6;

% ---- Restrict to multi-obs trajectories for SILA training --------------
u_uid = unique(uid);
multi = false(numel(uid),1);
for k = 1:numel(u_uid)
    mk = (uid == u_uid(k));
    if sum(mk) > 1, multi(mk) = true; end
end
if numel(unique(uid(multi))) < 2
    return
end

% ---- Threshold ---------------------------------------------------------
if use_gmm_here
    try
        gmm_row = fit_gmm_threshold(oid, a, vv, opts);
    catch
        return
    end
    if isnan(gmm_row.threshold)
        return
    end
    thr = gmm_row.threshold;
else
    thr = thr_fixed;
end

% ---- SILA fit ----------------------------------------------------------
try
    if isempty(opts.sk)
        [tsila_b, tdrs_b] = SILA(a(multi), vv(multi), uid(multi), dt, thr, maxi);
    else
        [tsila_b, tdrs_b] = SILA(a(multi), vv(multi), uid(multi), dt, thr, maxi, opts.sk);
    end
catch
    return
end

% ---- Onset estimation on the FULL block --------------------------------
try
    onset = SILA_estimate(tsila_b, a, vv, uid, ...
        'align_event',    opts.align_event, ...
        'truncate_aget0', opts.truncate_aget0, ...
        'extrap_years',   opts.extrap_years);
catch
    return
end

% One onset per unique trajectory id
[uu, ia] = unique(onset.subid, 'stable');
out = struct();
out.uid            = uu(:);
out.estaget0       = onset.estaget0(ia);
out.threshold_used = thr;
if opts.save_boot_tsila
    out.tsila = tsila_b;
    out.tdrs  = tdrs_b;
else
    out.tsila = [];
    out.tdrs  = [];
end
end


% =========================================================================
% LOCAL: vertcat tables from a cell array, ignoring empty cells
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
% LOCAL: pack the run-metadata struct
% =========================================================================
function meta = pack_meta(opts, levels, rep_pooled_ok, rep_level_ok, B)
    meta = struct();
    meta.options          = opts;
    meta.levels           = levels;
    meta.B                = B;
    meta.n_pooled_success = sum(rep_pooled_ok);
    meta.rep_pooled_ok    = rep_pooled_ok;
    meta.rep_level_ok     = rep_level_ok;
    meta.level_success_n  = sum(rep_level_ok, 1);
end


% =========================================================================
% LOCAL: fit a 2-component GMM and derive the threshold
%   (carried over from SILA_GMM_hybrid_bootstrap_light, unchanged logic)
% =========================================================================
function row = fit_gmm_threshold(orig_subid, age_obs, val_obs, opts)
    switch opts.gmm_input
        case 'baseline'
            x = per_subject_value(orig_subid, age_obs, val_obs, 'first');
        case 'last'
            x = per_subject_value(orig_subid, age_obs, val_obs, 'last');
        case 'average'
            uids = unique(orig_subid);
            x    = nan(numel(uids), 1);
            for i = 1:numel(uids)
                x(i) = mean(val_obs(orig_subid == uids(i)), 'omitnan');
            end
        case 'all'
            x = val_obs;
    end
    x = x(~isnan(x)); x = x(:);
    if numel(x) < 4
        error('GMM needs >= 4 observations to fit 2 components (got %d)', numel(x));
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
    sigmas  = sqrt(squeeze(gm.Sigma)); sigmas = sigmas(:);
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
    row.bootstrap     = NaN;
    row.model         = "";
end


% =========================================================================
% LOCAL: first/last non-NaN value per subject by age
% =========================================================================
function x = per_subject_value(orig_subid, age_obs, val_obs, which_end)
    uids = unique(orig_subid);
    x    = nan(numel(uids), 1);
    switch which_end
        case 'first', sort_dir = 'ascend';
        case 'last',  sort_dir = 'descend';
    end
    for i = 1:numel(uids)
        mask    = orig_subid == uids(i);
        ages_i  = age_obs(mask);
        vals_i  = val_obs(mask);
        [~, ord] = sort(ages_i, sort_dir);
        vs       = vals_i(ord);
        iv       = find(~isnan(vs), 1, 'first');
        if ~isempty(iv), x(i) = vs(iv); end
    end
end
