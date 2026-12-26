% Parametric statcond has no surrogates: alpha must still return the mask.
base = sin((1:4)'*(1:10));
oneway = { base, cos((1:4)'*(1:10)) + 2 };
twoway = { base, oneway{2}, base.^2; oneway{2}, base, base.^3 };

st = statcond(oneway, 'method', 'param', 'alpha', 0.05, 'structoutput', 'on', 'verbose', 'off');
assert(isequal(size(st.mask), [4 1]) && all(st.mask));
assert(isequal(st.mask, st.pval < 0.05));

st = statcond(twoway, 'method', 'param', 'alpha', 0.05, 'structoutput', 'on', 'verbose', 'off');
assert(iscell(st.mask) && numel(st.mask) == 3);
for i = 1:3
  assert(isequal(st.mask{i}, st.pval{i} < 0.05));
end

% Resampling still returns the interval.
st = statcond(oneway, 'method', 'perm', 'naccu', 50, 'alpha', 0.05, 'structoutput', 'on', 'verbose', 'off');
assert(isequal(size(st.ci), [2 4]));
