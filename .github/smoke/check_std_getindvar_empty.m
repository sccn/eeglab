% Missing numeric values must not shift subject indices for later sessions.
separate = {{'S01'}, {'S02'}};
both = {{'S01', 'S02'}, {'S01', 'S02'}};
cases = {
  {'S01', 'S01', 'S02'},               {1, [], 2},       separate, 'off'
  {'S01', 'S01', 'S02'},               {[], 1, 2},       separate, 'off'
  {'S01', 'S01', 'S01', 'S02', 'S02'}, {1, [], 2, 1, 2}, both,     'on'
  {'S01', 'S01', 'S02', 'S02'},        {1, 2, 1, 2},     both,     'on'
};

for k = 1:size(cases, 1)
  STUDY = struct();
  STUDY.datasetinfo = struct('subject', cases{k, 1}, 'session', cases{k, 2});
  STUDY.subject = unique(cases{k, 1});
  STUDY.design = [];
  STUDY.changrp = [];
  STUDY.cluster = [];

  [factor, values, subjects, paired] = std_getindvar(STUDY);
  assert(isequal(factor, {'session'}));
  assert(isequal(values{1}, {1, 2}));
  assert(isequal(subjects{1}, cases{k, 3}));
  assert(strcmp(paired{1}, cases{k, 4}));

  STUDY = std_makedesign(STUDY, [], 1, 'variable1', 'session', 'variable2', 'none');
  assert(strcmp(STUDY.design(1).variable(1).pairing, cases{k, 4}));
end
