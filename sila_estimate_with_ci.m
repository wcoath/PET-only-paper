function [subj, scans] = sila_estimate_with_ci(tsila_est, tsila_time_lower, tsila_time_upper, age, val, subid, varargin)
% SILA_ESTIMATE_WITH_CI  Estimated amyloid onset age (EAOA) and time from
% amyloid positivity, with 95% CIs, from the released pooled trajectory.
%
%   [subj, scans] = sila_estimate_with_ci(tsila_est, tsila_time_lower, ...
%                       tsila_time_upper, age, val, subid)
%
% Aligns every scan to three curves with SILA_estimate.m:
%   tsila_est        - pooled estimate trajectory
%   tsila_time_lower - 2.5th percentile of time-from-positivity at each CL
%   tsila_time_upper - 97.5th percentile of time-from-positivity at each CL
% (all three are tables with at least the columns val and adtime, e.g. the
% *_tsila_estimate / _time_lower / _time_upper CSVs read with readtable).
%
% Inputs
%   age   - age at each scan (years)
%   val   - Centiloid at each scan
%   subid - participant identifier for each scan (numeric or cellstr)
%
% Optional name-value pairs (defaults match the published analysis)
%   'align_event'    - 'last' (default), 'first' or 'all'
%   'truncate_aget0' - 'yes' (default) or 'no'
%   'extrap_years'   - [] (default) = max(adtime) of EACH curve, i.e. the
%                      linear extrapolation beyond the curve uses the full
%                      trajectory after positivity; or a number of years.
%
% Outputs
%   subj  - one row per participant:
%           orig_subid, n_obs, last_age, last_val,
%           estaget0, estaget0_lower, estaget0_upper
%   scans - one row per scan (sorted by participant and age):
%           subid, age, val, estdtt0, estdtt0_lower, estdtt0_upper, estpos
%
% CI mapping: estaget0 = age - time from positivity, so the time_upper
% curve gives the LOWER EAOA bound and the time_lower curve the UPPER bound.
% CIs reflect trajectory (model) uncertainty only, not measurement error,
% and are exact (relative to aligning to every bootstrap curve) for
% 'first'/'last' alignment of scans within the curves' Centiloid range;
% they are approximate for 'all' alignment and for extrapolated scans.

p = inputParser();
addParameter(p, 'align_event',    'last', @(x) any(strcmp(x, {'first','last','all'})));
addParameter(p, 'truncate_aget0', 'yes',  @(x) any(strcmp(x, {'yes','no'})));
addParameter(p, 'extrap_years',   [],     @(x) isempty(x) || (isnumeric(x) && isscalar(x)));
parse(p, varargin{:});
aevent = p.Results.align_event;
trunc  = p.Results.truncate_aget0;
extyrs = p.Results.extrap_years;

if ~strcmp(aevent, 'last') && ~strcmp(aevent, 'first')
    warning('sila_estimate_with_ci:approx', ...
        'CIs from 3 curves are approximate for align_event = ''%s''.', aevent);
end

age = age(:); val = val(:); subid = subid(:);
curves = {tsila_est, tsila_time_lower, tsila_time_upper};
% SILA_estimate needs numeric ids: map any id type to 1..nSub and back
[usub, ~, sid] = unique(subid, 'stable');
nSub = numel(usub);

eaoa  = nan(nSub, 3);
outs  = cell(1, 3);
for c = 1:3
    ts = sortrows(curves{c}, 'adtime');
    if isempty(extyrs), ext_c = max(ts.adtime); else, ext_c = extyrs; end
    o = SILA_estimate(ts, age, val, sid, ...
        'align_event',    aevent, ...
        'extrap_years',   ext_c, ...
        'truncate_aget0', trunc);
    outs{c} = o;
    eaoa(:, c) = collapse_to_subject(o, (1:nSub)');
end

% --- participant-level output -------------------------------------------
n_obs = zeros(nSub, 1); last_age = nan(nSub, 1); last_val = nan(nSub, 1);
for q = 1:nSub
    ids = sid == q;
    n_obs(q) = sum(ids);
    a = age(ids); v = val(ids);
    [last_age(q), il] = max(a);
    last_val(q) = v(il);
end

subj = table(usub, n_obs, last_age, last_val, eaoa(:, 1), eaoa(:, 3), eaoa(:, 2), ...
    'VariableNames', {'orig_subid','n_obs','last_age','last_val', ...
                      'estaget0','estaget0_lower','estaget0_upper'});

% --- scan-level output (SILA_estimate rows share the same sort order) ----
o_est = outs{1}; o_lo = outs{2}; o_hi = outs{3};
scans = table(usub(o_est.subid), o_est.age, o_est.val, ...
              o_est.estdtt0, o_lo.estdtt0, o_hi.estdtt0, o_est.estpos, ...
    'VariableNames', {'subid','age','val','estdtt0','estdtt0_lower','estdtt0_upper','estpos'});
end

% -------------------------------------------------------------------------
function e = collapse_to_subject(tout, canonical_ids)
% One estaget0 per participant, taken at their latest observation.
    [~, ia] = unique(tout.subid, 'last');
    [tf, loc] = ismember(canonical_ids, tout.subid(ia));
    e = nan(numel(canonical_ids), 1);
    v = tout.estaget0(ia);
    e(tf) = v(loc(tf));
end
