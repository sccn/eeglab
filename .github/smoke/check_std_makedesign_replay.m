% Replaying history must preserve disabled design variables even when groups differ.
A = repmat(EEGep, 1, 4);
conditions = {'left', 'right', 'left', 'right'};
subjects = {'S01', 'S01', 'S02', 'S02'};
groups = {'A', 'A', 'B', 'B'};
for k = 1:4
  A(k).condition = conditions{k};
  A(k).subject = subjects{k};
  A(k).group = groups{k};
end
[S0, ALLEEG] = std_editset([], A, 'name', 'r', 'updatedat', 'off');

cases = {
  'condition', 'none',  {'condition'}
  'group',     'none',  {'group'}
  'none',      'group', {'group'}
  'none',      'none',  {}
  'condition', 'group', {'condition', 'group'}
};
for k = 1:size(cases, 1)
  [S, com] = std_makedesign(S0, ALLEEG, 1, 'variable1', cases{k, 1}, 'variable2', cases{k, 2});
  STUDY = S0;
  eval(com);
  if isempty(cases{k, 3})
    assert(isempty(STUDY.design(1).variable));
  else
    assert(isequal({STUDY.design(1).variable.label}, cases{k, 3}));
  end
  assert(isequal(STUDY.design(1), S.design(1)));

  if k == 1
    % pop_studydesign passes the design structure back to std_makedesign.
    [S, com] = std_makedesign(S0, ALLEEG, 1, S.design(1));
    STUDY = S0;
    eval(com);
    assert(isequal({STUDY.design(1).variable.label}, {'condition'}));
    assert(isequal(STUDY.design(1), S.design(1)));
  end
end
