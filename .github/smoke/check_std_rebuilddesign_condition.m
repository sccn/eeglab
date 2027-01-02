% Rebuilding must use the same condition levels as design creation.
cases = {
  {'pre', 'post'}, {'a', 'b'}, {'post', 'pre'}
  {'pre', 'pre'},  {'a', 'b'}, {'a', 'b'}
  {'pre', 'post'}, {'a', 'a'}, {'post', 'pre'}
};
for k = 1:size(cases, 1)
  t = struct('condition', cases{k, 2});
  S = struct();
  S.subject = {'S1'};
  S.design = [];
  S.changrp = [];
  S.cluster = [];
  S.datasetinfo = struct('subject', {'S1', 'S1'}, 'condition', cases{k, 1}, 'trialinfo', {t, t});

  S = std_makedesign(S, [], 1, 'variable1', 'condition', 'variable2', 'none');
  assert(isequal({S.design.variable.label}, {'condition'}));
  assert(isequal(S.design.variable.value, cases{k, 3}));
  S = std_rebuilddesign(S, []);
  assert(isequal({S.design.variable.label}, {'condition'}));
  assert(isequal(S.design.variable.value, cases{k, 3}));
end
