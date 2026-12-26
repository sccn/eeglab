% A group chosen as the first factor must not also be the default second factor.
outdir = tempname;
mkdir(outdir);
cleanup = onCleanup(@() rmdir(outdir, 's'));
groups = {'pre', 'post'};
fpz = find(strcmpi({EEGep.chanlocs.labels}, 'FPz'));
for k = 1:2
  E = EEGep;
  E.subject = 'S01';
  E.group = groups{k};
  if k == 2
    E.data = 3 * E.data;
  end
  E.icaact = [];
  E = eeg_checkset(E);
  ref{k} = mean(double(E.data(fpz, :, :)), 3)';
  filename = [E.group '.set'];
  pop_saveset(E, 'filename', filename, 'filepath', outdir);
  commands{k} = {'index' k 'load' fullfile(outdir, filename)};
end
[original, ALLEEG] = std_editset([], [], 'name', 'groups', 'commands', commands, 'updatedat', 'off');
[groupStudy, com] = std_makedesign(original, ALLEEG, 1, 'variable1', 'group');
vars = groupStudy.design(1).variable;
assert(isequal({vars.label}, {'group'}));
assert(isequal(sort(vars.value), sort(groups)));
control = std_makedesign(original, ALLEEG, 1, 'variable1', 'group', 'variable2', 'none');
assert(isequal(vars, control.design(1).variable));
STUDY = original;
eval(com);
assert(isequal(vars, STUDY.design(1).variable));

% An explicit second group, including one in a saved design, is not a default.
explicit = std_makedesign(original, ALLEEG, 1, 'variable1', 'group', 'variable2', 'group');
assert(isequal({explicit.design(1).variable.label}, {'group', 'group'}));
restored = std_makedesign(original, ALLEEG, 1, explicit.design(1));
assert(isequal(restored.design(1).variable, explicit.design(1).variable));

% Octave lacks datetime in std_savedat.
if ~exist('OCTAVE_VERSION', 'builtin')
  [STUDY, ALLEEG] = std_precomp(groupStudy, ALLEEG, 'channels', 'erp', 'on', 'recompute', 'on');
  [~, erp] = std_erpplot(STUDY, ALLEEG, 'channels', {'FPz'}, 'noplot', 'on');
  assert(numel(erp) == 2);
  for k = 1:2
    expected = ref{strcmp(groups, vars.value{k})};
    assert(numel(erp{k}) == EEGep.pnts);
    assert(max(abs(double(erp{k}(:)) - expected)) < 1e-4);
  end
end
clear cleanup

% When both factors vary, retain the default group and respect explicit choices.
commands = {{'index' 1 'subject' 'S01' 'group' 'A' 'condition' 'left'} ...
            {'index' 2 'subject' 'S01' 'group' 'A' 'condition' 'right'} ...
            {'index' 3 'subject' 'S02' 'group' 'B' 'condition' 'left'} ...
            {'index' 4 'subject' 'S02' 'group' 'B' 'condition' 'right'}};
[original, ALLEEG] = std_editset([], repmat(EEGep, 1, 4), 'commands', commands, 'updatedat', 'off');
STUDY = std_makedesign(original, ALLEEG);
assert(isequal({STUDY.design(1).variable.label}, {'condition', 'group'}));
STUDY = std_makedesign(original, ALLEEG, 1, 'variable1', 'condition');
assert(isequal({STUDY.design(1).variable.label}, {'condition', 'group'}));
STUDY = std_makedesign(original, ALLEEG, 1, 'variable1', 'condition', 'variable2', 'none');
assert(isequal({STUDY.design(1).variable.label}, {'condition'}));
STUDY = std_makedesign(original, ALLEEG, 1, 'variable1', 'group', 'variable2', 'condition');
assert(isequal({STUDY.design(1).variable.label}, {'group', 'condition'}));
