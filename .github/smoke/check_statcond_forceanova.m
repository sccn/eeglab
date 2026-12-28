% A forced ANOVA of two groups is named as an ANOVA and returns F in the f field.
x = {1:3, (2:4).^2};
opt = {'structoutput', 'on'};
% paired, F, df, name of the ANOVA, name of the t test
cases = {
  'off', 529/112, [1 4], 'Using 1-way ANOVA (equivalent to Matlab anova1)', 'Using unpaired t-test'
  'on',  529/76,  [1 2], 'Using 1-way repeated measure ANOVA',              'Using paired t-test'
};
for k = 1:size(cases, 1)
  [pairing, F, df, anovaName, ttestName] = cases{k, :};
  for data = {x, x'} % the column layout is transposed by statcond
    out = evalc('s = statcond(data{1}, ''paired'', pairing, ''forceanova'', ''on'', opt{:});');
    assert(~isempty(strfind(out, 'computing F values')) && ~isempty(strfind(out, anovaName)));
    assert(isempty(strfind(out, 'T values')) && isempty(strfind(out, 't-test')));
    assert(isfield(s, 'f') && ~isfield(s, 't'));
    assert(abs(s.f - F) < 1e-9 && isequal(s.f, s.stat) && isequal(s.df, df));
  end

  % F is the square of the equal variance t, with the same p value
  out = evalc('t = statcond(x, ''paired'', pairing, ''variance'', ''homogenous'', opt{:});');
  assert(~isempty(strfind(out, 'computing T values')) && ~isempty(strfind(out, ttestName)));
  assert(isfield(t, 't') && ~isfield(t, 'f') && isequal(t.t, t.stat));
  assert(abs(t.t^2 - s.f) < 1e-9 && abs(t.pval - s.pval) < 1e-9);

  % the field does not depend on the method
  s = statcond(x, 'paired', pairing, 'forceanova', 'on', 'method', 'perm', ...
    'naccu', 20, 'verbose', 'off', opt{:});
  assert(isfield(s, 'f') && ~isfield(s, 't') && abs(s.f - F) < 1e-9);
end
