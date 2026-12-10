function d = PI_DoF(z, C, fraction, endpoint_policy)
%PI_DOF Connected above-threshold interval containing a global maximum.
% endpoint_policy: 'sampled' or 'linear'. Linear crossings are estimates.
% For tied maxima, select the longest connected sampled run, then the first.
% A scan-boundary truncation is flagged; its reported width is not a resolved
% DoF. The observed above-threshold span is retained separately.
z = z(:).';
C = C(:).';
assert(numel(z) == numel(C) && numel(z) >= 2 && isreal(z) && isreal(C) ...
    && all(isfinite(z)) && all(diff(z) > 0), ...
    'Use matching curves on a strictly increasing axial grid.');
assert(isscalar(fraction) && isreal(fraction) && isfinite(fraction) ...
    && fraction > 0 && fraction <= 1, 'Provide a fraction in (0,1].');
assert(any(strcmp(endpoint_policy,{'sampled','linear'})), ...
    'Specify sampled or linear endpoint determination.');
d.width_m = NaN;
d.endpoints_m = [NaN NaN];
d.observed_span_m = NaN;
d.brackets_m = nan(2,2);
d.boundary_truncated = [false false];
d.peak_tied = false;
d.Cmax = NaN;
d.threshold = NaN;
d.endpoint_policy = endpoint_policy;
if any(~isfinite(C))
    d.status = 'undefined fidelity samples';
    return;
end
d.Cmax = max(C);
d.threshold = fraction*d.Cmax;
if d.Cmax <= 0
    d.status = 'nonpositive peak fidelity';
    return;
end
pass = C >= d.threshold;
first = find(diff([false pass]) == 1);
last = find(diff([pass false]) == -1);
eligible = false(size(first));
for j = 1:numel(first)
    eligible(j) = any(C(first(j):last(j)) == d.Cmax);
end
ids = find(eligible);
span = z(last(ids))-z(first(ids));
[~,choice] = max(span);
lo = first(ids(choice));
hi = last(ids(choice));
d.peak_tied = nnz(C == d.Cmax) > 1;
d.sample_indices = [lo hi];
d.observed_span_m = z(hi)-z(lo);
d.boundary_truncated = [lo == 1, hi == numel(z)];
ends = [z(lo),z(hi)];
if lo > 1
    d.brackets_m(1,:) = z([lo-1 lo]);
    if strcmp(endpoint_policy,'linear')
        ends(1) = crossing(z(lo-1),z(lo),C(lo-1),C(lo),d.threshold);
    end
end
if hi < numel(z)
    d.brackets_m(2,:) = z([hi hi+1]);
    if strcmp(endpoint_policy,'linear')
        ends(2) = crossing(z(hi),z(hi+1),C(hi),C(hi+1),d.threshold);
    end
end
d.endpoints_m = ends;
if any(d.boundary_truncated)
    d.status = 'scan boundary truncates the interval';
else
    d.width_m = ends(2)-ends(1);
    d.status = 'endpoints bracketed by sampled data';
end
end

function zc = crossing(za,zb,ca,cb,threshold)
zc = za+(threshold-ca)*(zb-za)/(cb-ca);
end
