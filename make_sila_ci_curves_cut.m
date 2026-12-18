%% make_sila_ci_curves_cut.m
% Build lower / upper 95% CI trajectory curves from SILA bootstrap curves,
% in the same format as the estimate tsila curve, so that each scan can be
% aligned 3 times with SILA_estimate.m (estimate, lower, upper) instead of
% once per bootstrap curve.
%
% Method
%   For every bootstrap curve b and every Centiloid value v on a grid, we
%   compute t_b(v): the time from positivity that SILA_estimate would assign
%   to a participant whose last scan has CL = v, using the SAME settings as
%   the published analysis:
%     - inside the curve: inverse of the curve on a 0.01-year grid
%     - above the curve:  upper linear extrapolation (extrap_years setting)
%     - below the curve:  lower linear extrapolation, then truncation at the
%                         curve's minimum adtime (truncate_aget0 = 'yes')
%   Every bootstrap curve therefore contributes at every CL value. The CI
%   curves are the 2.5th / 97.5th percentiles of t_b(v) across curves at
%   each v (horizontal quantiles), so aligning a scan to them reproduces the
%   1000-curve CI for align_event = 'last'.
%
%   RELEASE VERSION: the CI curves are then cut to the Centiloid range of the
%   estimate curve. Beyond that range, all three curves (estimate, lower,
%   upper) are extended by SILA_estimate's own linear extrapolation
%   (extrap_years setting: max(adtime) by default, or e.g. 3) and truncation, so out-of-range scans are
%   handled identically for the estimate and its CI. Within the range the CI
%   reproduces the 1000-curve CI; outside it, the CI is an extrapolation and
%   will differ slightly from the 1000-curve CI.
%
% Outputs (CSV, same columns as the estimate tsila + 'curve')
%   *_tsila_estimate.csv    : the pooled estimate curve (unchanged)
%   *_tsila_time_lower.csv  : 2.5th percentile of time at each CL
%   *_tsila_time_upper.csv  : 97.5th percentile of time at each CL
%   *_tsila_ci_summary.csv  : lookup table at the estimate curve's CL values:
%                             val, adtime, adtime_lower, adtime_upper,
%                             ci_width, mrate (for documentation / tables)
%
% Mapping to EAOA (estaget0 = age - time from positivity):
%   time_upper curve -> LOWER 95% bound of estaget0, UPPER bound of estdtt0
%   time_lower curve -> UPPER 95% bound of estaget0, LOWER bound of estdtt0
%
% Alignment defaults (match sila_realign_full_sample_*final_full_pooled.m):
%   align_event = 'last', truncate_aget0 = 'yes',
%   extrap_years = max(adtime) of EACH curve by default (see extrap_years
%   setting; 3 = SILA_estimate's own default). Use sila_estimate_with_ci.m to
%   apply all three curves with these defaults.
%
% Notes
%   The CI is narrowest near the threshold and widens with distance from it. CIs reflect trajectory
%   (model) uncertainty only, not scan measurement error. Participants whose
%   last scan lies below the bottom of the curves receive truncated EAOAs
%   (a bound, not an estimate); their CI reflects where the curves start.

clear; clc;

%% ------------------------------------------------------------------------
%  Settings
%  ------------------------------------------------------------------------
base = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/output/';
est_file  = [base 'final_full_pooled_models/wcwm_final_pooled_single_tsila.csv'];
boot_file = [base 'final_full_pooled_bootstrap/wcwm_final_pooled_bootstrap_boot_tsila.csv'];
out_dir   = [base 'final_full_pooled_models/ci_curves/'];
out_stub  = 'wcwm_final_pooled';
% Linear extrapolation window used by SILA_estimate beyond each curve:
%   []  = max(adtime) of each curve, i.e. the full trajectory after positivity
%         (as in the published analysis / realign scripts)
%   3   = SILA_estimate's own default (last / first 3 years of the curve)
extrap_years = 3;

out_tag   = '_cut';   % suffix for outputs of this version
if ~isempty(extrap_years)
    out_tag = sprintf('%s_ext%g', out_tag, extrap_years);   % keep outputs separate
end

ci_level    = 0.95;   % confidence level
cl_min      = -100;   % CL range covered by the CI curves; should span the
cl_max      = 300;    %   CL values users will input (beyond it, CI curves extrapolate)
val_step    = 0.1;    % CL grid spacing used to compute quantiles
out_dt      = 0.01;   % adtime spacing of the output CI curves (years)
smooth_cl   = 0;      % optional Gaussian smoothing window (CL) inside the bootstrap curve range; 0 = none (exact)
anchor_thr  = false;  % true = force time = 0 exactly at the threshold CL (adds a small constant offset vs the 1000-curve CI)
n_plot_boot = 200;    % bootstrap curves drawn in the figure
show_exact_width = false;  % also draw the exact 1000-curve CI width (grey) for reference

% Optional validation against the existing 1000-curve realigned CIs
run_validation = true;
sila_path  = 'G:/Team/Betthauser_LAB/Analyses/wcoath/projects/MRguided_SILA/scripts/SILA-AD-Biomarker-main';
scan_file  = ['G:/Team/Betthauser_LAB/Analyses/wcoath/projects/PETonly_clock_paper/data/' ...
              'MR-free_suvr_cl_combined_full_adjustment_finalfull_demog.csv'];
val_proc   = 'TEMPOS-COMP';   % 'wcwm' = TEMPOS-COMP, 'wc' = TEMPOS-WC
boot_ci_file = [base 'final_full_pooled_bootstrap/realign_full_sample/' out_stub '_bootstrap_ci_table.csv'];
single_file  = [base 'final_full_pooled_models/realign_full_sample/' out_stub '_single_onsets_realigned.csv'];

if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% ------------------------------------------------------------------------
%  Load curves
%  ------------------------------------------------------------------------
test = sortrows(readtable(est_file), 'adtime');
tb   = readtable(boot_file);

thr = interp1(test.adtime, test.val, 0);     % threshold CL (value at adtime = 0)
[ukeys, ~, kidx] = unique(tb.bootstrap);
nb = numel(ukeys);
curves = cell(nb, 1);
for g = 1:nb
    curves{g} = sortrows(tb(kidx == g, :), 'adtime');
end
fprintf('Estimate curve: %d points, threshold = %.2f CL\n', height(test), thr);
fprintf('Bootstrap curves: %d\n', nb);

%% ------------------------------------------------------------------------
%  Time from positivity at each CL, for every bootstrap curve
%  ------------------------------------------------------------------------
vgrid = (cl_min:val_step:cl_max)';
T     = nan(numel(vgrid), nb);
inside = false(numel(vgrid), nb);
for b = 1:nb
    [T(:, b), inside(:, b)] = time_at_cl(curves{b}, vgrid, extrap_years);
end
cover = mean(inside, 2);   % fraction of curves for which v lies inside the curve

alpha = (1 - ci_level) / 2;
t_lo  = quantile(T, alpha,     2);
t_md  = quantile(T, 0.5,       2);
t_hi  = quantile(T, 1 - alpha, 2);

% smooth only where most curves are interpolated (not extrapolated/truncated)
in_rng = cover >= 0.5;
t_lo_s = smooth_time_curve(vgrid, t_lo, thr, smooth_cl, val_step, in_rng, anchor_thr);
t_hi_s = smooth_time_curve(vgrid, t_hi, thr, smooth_cl, val_step, in_rng, anchor_thr);
fprintf('Time at threshold (%.2f CL): lower curve %.3f y, upper curve %.3f y\n', ...
        thr, interp1(vgrid, t_lo_s, thr), interp1(vgrid, t_hi_s, thr));
nonmono = mean(diff(t_lo) < 0 | diff(t_hi) < 0);
fprintf('Raw quantile curves non-monotone at %.2f%% of grid steps (made monotone)\n', 100 * nonmono);

fprintf('Bootstrap curves cover %.1f to %.1f CL for >= 50%% of curves\n', ...
        vgrid(find(in_rng, 1, 'first')), vgrid(find(in_rng, 1, 'last')));

%% ------------------------------------------------------------------------
%  Convert to tsila tables (same columns as the estimate)
%  ------------------------------------------------------------------------
% cut the CI curves to the CL range of the estimate curve; beyond it,
% SILA_estimate extrapolates all three curves in the same way
est_rng = [min(test.val), max(test.val)];
in_est  = vgrid >= est_rng(1) & vgrid <= est_rng(2);
fprintf('CI curves cut to the estimate curve range: %.1f to %.1f CL\n', est_rng(1), est_rng(2));

tsila_lo  = to_tsila(vgrid(in_est), t_lo_s(in_est), out_dt, 'time_lower');
tsila_hi  = to_tsila(vgrid(in_est), t_hi_s(in_est), out_dt, 'time_upper');
tsila_est = test;
tsila_est.curve = repmat({'estimate'}, height(tsila_est), 1);

% sanity checks
[vu, iu] = unique(cummax(test.val));
t_est_v  = interp1(vu, test.adtime(iu), vgrid);
ok = ~isnan(t_est_v);
outside = ok & (t_est_v < t_lo_s - 1e-9 | t_est_v > t_hi_s + 1e-9);
fprintf('Estimate curve outside the CI band at %.1f%% of CL values within its range\n', ...
        100 * sum(outside) / sum(ok));
for c = {tsila_lo, tsila_hi}
    tc = c{1};
    assert(any(tc.adtime == 0), 'adtime grid does not contain 0');
    assert(all(diff(tc.adtime) > 0), 'adtime not strictly increasing');
end

writetable(tsila_est, [out_dir out_stub out_tag '_tsila_estimate.csv']);
writetable(tsila_lo,  [out_dir out_stub out_tag '_tsila_time_lower.csv']);
writetable(tsila_hi,  [out_dir out_stub out_tag '_tsila_time_upper.csv']);
writetable(table(vgrid, t_lo, t_md, t_hi, t_lo_s, t_hi_s, cover, ...
    'VariableNames', {'val','time_q_lower','time_median','time_q_upper', ...
                      'time_lower_smoothed','time_upper_smoothed','frac_curves_inside'}), ...
    [out_dir out_stub out_tag '_time_quantiles_by_cl.csv']);

% summary lookup table at the estimate curve's CL values: time from
% positivity with its 95% CI at each point of the released estimate curve
% (read from the same fine-grid CI curves used by the tool)
ci_summary = table();
ci_summary.val          = test.val;
ci_summary.adtime       = test.adtime;
ci_summary.adtime_lower = interp1(vgrid, t_lo_s, test.val);
ci_summary.adtime_upper = interp1(vgrid, t_hi_s, test.val);
ci_summary.ci_width     = ci_summary.adtime_upper - ci_summary.adtime_lower;
ci_summary.mrate        = test.mrate;
writetable(ci_summary, [out_dir out_stub out_tag '_tsila_ci_summary.csv']);
fprintf('CI summary table: %d rows at the estimate curve''s CL values\n', height(ci_summary));

%% ------------------------------------------------------------------------
%  Plot
%  ------------------------------------------------------------------------
x_rng = [min(test.adtime) - 5, max(test.adtime) + 5];
y_rng = [min(test.val) - 10, max(test.val) + 30];

fig = figure('Color', 'w', 'Position', [100 100 1150 460]);
subplot(1, 2, 1); hold on
rng(1);
pick = randperm(nb, min(nb, n_plot_boot));
for b = pick
    plot(curves{b}.adtime, curves{b}.val, '-', 'Color', [0.7 0.7 0.7 0.25], 'LineWidth', 0.5);
end
h1 = plot(tsila_est.adtime, tsila_est.val, '-',  'Color', [0 0.447 0.741], 'LineWidth', 2);
h2 = plot(tsila_lo.adtime,  tsila_lo.val,  '--', 'Color', [0.85 0.325 0.098], 'LineWidth', 1.5);
h3 = plot(tsila_hi.adtime,  tsila_hi.val,  '--', 'Color', [0.466 0.674 0.188], 'LineWidth', 1.5);
xline(0, ':k'); yline(thr, ':k');
xlim(x_rng); ylim(y_rng);
xlabel('Time from amyloid positivity (years)');
ylabel('Centiloid');
title('Pooled trajectory with 95% CI curves (cut to estimate range)');
legend([h1 h2 h3], {'Estimate', sprintf('Time %.1f%%ile', 100*alpha), ...
        sprintf('Time %.1f%%ile', 100*(1-alpha))}, 'Location', 'northwest', 'Box', 'off');
text(0.98, 0.04, sprintf('Grey: %d of %d bootstrap curves', numel(pick), nb), ...
     'Units', 'normalized', 'HorizontalAlignment', 'right', 'Color', [0.4 0.4 0.4]);
box on; grid on; set(gca, 'FontSize', 12);

subplot(1, 2, 2); hold on
% CI width as the released tool gives it: SILA_estimate behaviour on the cut
% lower / upper curves (interpolation inside the estimate range, linear
% extrapolation and truncation outside it), over the full range of the data.
data_rng = [cl_min, cl_max];
if exist(scan_file, 'file')
    td = readtable(scan_file, 'VariableNamingRule', 'preserve');
    td = td(td.drop_flag == 0 & strcmp(td.proc, val_proc), :);
    data_rng = [min(td.cl), max(td.cl)];
end
vplot  = (floor(data_rng(1)):val_step:ceil(data_rng(2)))';
w_lo   = time_at_cl(sortrows(tsila_lo, 'adtime'), vplot, extrap_years);
w_hi   = time_at_cl(sortrows(tsila_hi, 'adtime'), vplot, extrap_years);
width3 = w_hi - w_lo;

in_e  = vplot >= est_rng(1) & vplot <= est_rng(2);
below = vplot <= est_rng(1);
above = vplot >= est_rng(2);

if show_exact_width   % optional reference: exact 1000-curve width
    plot(vgrid, t_hi - t_lo, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 1);
end
h_in = plot(vplot(in_e),  width3(in_e),  '-',  'Color', [0 0 0], 'LineWidth', 2);
h_ex = plot(vplot(below), width3(below), '--', 'Color', [0 0 0], 'LineWidth', 1.5);
plot(vplot(above), width3(above), '--', 'Color', [0 0 0], 'LineWidth', 1.5);
xline(thr, ':k');
xlim(data_rng);
ylim([0, max(width3) * 1.1]);
xlabel('Centiloid');
ylabel('95% CI width (years)');
title('Time uncertainty by Centiloid level');
if show_exact_width
    legend({'1000-curve (exact)', 'Within modeled range', 'Extrapolated'}, ...
           'Location', 'north', 'Box', 'off');
else
    legend([h_in h_ex], {'Within modeled range', 'Extrapolated'}, 'Location', 'north', 'Box', 'off');
end
box on; grid on; set(gca, 'FontSize', 12);

print(fig, [out_dir out_stub out_tag '_tsila_ci_curves.png'], '-dpng', '-r300');

%% ------------------------------------------------------------------------
%  Optional validation: 3 curves vs existing 1000-curve realigned CIs
%  ------------------------------------------------------------------------
if run_validation
    addpath(sila_path);
    t = readtable(scan_file);
    t = t(t.drop_flag == 0, :);
    t = t(strcmp(t.proc, val_proc), :);

    [subj, ~] = sila_estimate_with_ci(tsila_est, tsila_lo, tsila_hi, t.pet_age, t.cl, t.subid, ...
                                      'extrap_years', extrap_years);
    if ~isempty(extrap_years)
        fprintf(['\nNote: extrap_years = %g, but the 1000-curve CIs and single-curve estimates\n' ...
                 'were computed with extrap_years = max(adtime). Differences for scans\n' ...
                 'beyond the curves (and the estimate check) reflect this choice.\n'], extrap_years);
    end

    boot_ci = readtable(boot_ci_file, 'VariableNamingRule', 'preserve');
    single  = readtable(single_file,  'VariableNamingRule', 'preserve');

    [tf, loc] = ismember(subj.orig_subid, boot_ci.orig_subid);
    cmp = subj(tf, :);
    cmp.boot_lower = boot_ci.lower(loc(tf));
    cmp.boot_upper = boot_ci.upper(loc(tf));
    [tf2, loc2] = ismember(cmp.orig_subid, single.orig_subid);
    cmp.single_estaget0 = nan(height(cmp), 1);
    cmp.single_estaget0(tf2) = single.estaget0(loc2(tf2));

    % position of each participant's last scan relative to the estimate curve
    lo_v = min(test.val); hi_v = max(test.val);
    cmp.position = repmat({'inside'}, height(cmp), 1);
    cmp.position(cmp.last_val < lo_v) = {'below'};
    cmp.position(cmp.last_val > hi_v) = {'above'};

    d_est = cmp.estaget0       - cmp.single_estaget0;
    d_lo  = cmp.estaget0_lower - cmp.boot_lower;
    d_hi  = cmp.estaget0_upper - cmp.boot_upper;

    fprintf('\nValidation: %d subjects (estimate curve spans %.1f-%.1f CL)\n', height(cmp), lo_v, hi_v);
    fprintf('  Estimate vs single-curve realign: max |diff| = %.3f y\n', max(abs(d_est), [], 'omitnan'));
    for pos = {'inside', 'below', 'above'}
        ix = strcmp(cmp.position, pos{1});
        summarise_diff(sprintf('Lower EAOA bound, last scan %-6s', pos{1}), d_lo(ix));
        summarise_diff(sprintf('Upper EAOA bound, last scan %-6s', pos{1}), d_hi(ix));
    end
    bad = cmp.estaget0 < cmp.estaget0_lower - 1e-6 | cmp.estaget0 > cmp.estaget0_upper + 1e-6;
    fprintf('  Estimate outside its own 3-curve CI: %d subjects', sum(bad));
    for pos = {'inside', 'below', 'above'}
        fprintf(' | %s: %d', pos{1}, sum(bad & strcmp(cmp.position, pos{1})));
    end
    fprintf('\n');
    cmp.estimate_outside_ci = bad;
    writetable(cmp, [out_dir out_stub out_tag '_ci_validation.csv']);

    cols = struct('inside', [0 0.447 0.741], 'below', [0.85 0.325 0.098], 'above', [0.494 0.184 0.556]);
    fv = figure('Color', 'w', 'Position', [100 100 950 430]);
    for s = 1:2
        subplot(1, 2, s); hold on
        for pos = {'inside', 'below', 'above'}
            ix = strcmp(cmp.position, pos{1});
            if s == 1, x = cmp.boot_lower(ix); y = cmp.estaget0_lower(ix);
            else,      x = cmp.boot_upper(ix); y = cmp.estaget0_upper(ix); end
            scatter(x, y, 12, cols.(pos{1}), 'filled');
        end
        refline(1, 0);
        if s == 1
            xlabel('1000-curve lower bound'); ylabel('3-curve lower bound'); title('EAOA lower 95% bound');
            legend({'Last scan inside curve', 'Below', 'Above'}, 'Location', 'northwest', 'Box', 'off');
        else
            xlabel('1000-curve upper bound'); ylabel('3-curve upper bound'); title('EAOA upper 95% bound');
        end
        box on; grid on;
    end
    print(fv, [out_dir out_stub out_tag '_ci_validation.png'], '-dpng', '-r300');
end

%% ========================================================================
%  Local functions
%  ========================================================================
function [t, inside] = time_at_cl(ts, v, extrap_years)
% Time from positivity that SILA_estimate assigns to a last scan with CL = v
% on curve ts, with align_event = 'last', truncate_aget0 = 'yes' and
% extrap_years = max(adtime) if extrap_years is empty, else extrap_years.
% Reproduces SILA_estimate exactly, including its
% nearest-value lookup on the (possibly non-monotone) curve:
%   id0 = argmin |mval - v|;  id0 == 1 -> lower extrapolation,
%   id0 == end -> upper extrapolation, otherwise tt(id0); then truncation.
    ad  = ts.adtime;
    vl  = ts.val;
    if nargin < 3 || isempty(extrap_years), ext = max(ad); else, ext = extrap_years; end

    % linear extrapolation models, as in SILA_estimate (OLS of val on adtime)
    iu = ad > max(ad) - ext;  pu = polyfit(ad(iu), vl(iu), 1);   % [slope, intercept]
    il = ad < min(ad) + ext;  pl = polyfit(ad(il), vl(il), 1);

    % curve on the 0.01-year grid used by SILA_estimate
    tt   = min(ad):0.01:max(ad);
    mval = interp1(ad, vl, tt);
    nm   = numel(mval);

    % nearest grid index for each v (first index on ties, as min() does)
    id0 = zeros(size(v));
    chunk = 250;
    for i1 = 1:chunk:numel(v)
        i2 = min(i1 + chunk - 1, numel(v));
        [~, id0(i1:i2)] = min(abs(mval - v(i1:i2)), [], 2);
    end

    t = nan(size(v));
    below  = id0 == 1;
    above  = id0 >= nm;
    inside = ~below & ~above;

    t(inside) = tt(id0(inside));
    t(below)  = (v(below) - pl(2)) / pl(1);
    t(above)  = (v(above) - pu(2)) / pu(1);

    % truncation: time at the last scan cannot precede the start of the curve
    t = max(t, min(ad));
end

function ts = smooth_time_curve(v, t, thr, smooth_cl, val_step, in_rng, anchor)
% Optionally smooth time-vs-CL inside the bootstrap range, enforce
% non-decreasing time (needed to express the curve as CL vs time), and
% optionally shift so that time = 0 exactly at the threshold.
    ts = t;
    if smooth_cl > 0
        w  = max(1, round(smooth_cl / val_step));
        ts(in_rng) = smoothdata(t(in_rng), 'gaussian', w);
    end
    ts = cummax(ts);
    if anchor
        ts = ts - interp1(v, ts, thr);
    end
end

function tout = to_tsila(v, t, dt, label)
% Convert a non-decreasing time-vs-CL curve into a SILA tsila table on a
% uniform adtime grid (multiples of dt, including 0).
%
% The bottom of the curve is a flat section in time (truncation at the
% curve start, t_min). It is written as a near-vertical step:
%   first grid point (<= t_min)    -> val = lowest CL on the grid (v(1))
%   next grid points               -> CL interpolated from the TOP of each
%                                     flat section onwards
% so a scan anywhere in the flat section matches the curve start (within
% dt), as on each bootstrap curve, instead of falling on an artificial
% slope (which happens if the flat section collapses to its lowest CL) or
% below the curve (which triggers the CI curve's own extrapolation if it
% collapses to its highest CL).
    [tu, iu] = unique(t, 'last');          % top of each flat section
    vu = v(iu);

    k0 = floor(min(tu) / dt);              % first grid point <= t_min
    k1 = floor(max(tu) / dt);
    adtime = round((k0:k1)' * dt, 10);

    val = interp1(tu, vu, adtime);         % NaN only at the first point if it precedes t_min
    val(1) = v(1);                         % start of the vertical step
    if numel(val) > 1 && isnan(val(2))
        val(2) = vu(1);
    end
    assert(~any(isnan(val)), 'to_tsila: unexpected NaN in resampled curve');

    n      = numel(adtime);
    time   = adtime - adtime(1);
    mrate  = gradient(val, adtime);
    sdrate = nan(n, 1); nsubs = nan(n, 1); sdval = nan(n, 1); ci95 = nan(n, 1);
    curve  = repmat({label}, n, 1);
    tout = table(val, time, adtime, mrate, sdrate, nsubs, sdval, ci95, curve);
end

function summarise_diff(label, d)
% Print median / 95th percentile / max absolute difference (years).
    d = d(~isnan(d));
    if isempty(d)
        fprintf('  %s: no subjects\n', label);
    else
        fprintf('  %s: n = %4d, median |diff| = %.3f y, 95th pct = %.3f y, max = %.3f y\n', ...
                label, numel(d), median(abs(d)), quantile(abs(d), 0.95), max(abs(d)));
    end
end
