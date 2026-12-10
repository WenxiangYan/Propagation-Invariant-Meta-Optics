function c = PI_pcc(X, T, roi)
%PI_PCC Spatial PCC on an explicitly supplied, common pixel set.
assert(isequal(size(X),size(T),size(roi)) && islogical(roi), ...
    'X, T and the logical ROI must share a grid.');
assert(isreal(X) && isreal(T), 'PCC requires real observables.');
x = double(X(roi));
t = double(T(roi));
if numel(x) < 2 || any(~isfinite(x)) || any(~isfinite(t))
    c = NaN;
    return;
end
x = x-mean(x);
t = t-mean(t);
denominator = norm(x)*norm(t);
if denominator == 0 || ~isfinite(denominator)
    c = NaN;
else
    c = sum(x.*t)/denominator;
    c = max(-1,min(1,c)); % Only numerical roundoff is clipped.
end
end
