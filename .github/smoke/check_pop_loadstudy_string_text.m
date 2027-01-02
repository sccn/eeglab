% MATLAB string labels should load like character vectors in a v7.3 STUDY.
if ~exist('OCTAVE_VERSION', 'builtin')
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  EEG = pop_select(EEGep, 'trial', 1:5);
  ALLEEG = pop_saveset(EEG, 'filename', 'one.set', 'filepath', folder);
  STUDY = std_editset([], ALLEEG, 'name', 'one', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'}});
  STUDY.datasetinfo.subject = string('S01');
  loaded = reload_study(STUDY, folder);
  assert(isequal(loaded.datasetinfo.subject, 'S01') && isequal(loaded.subject, {'S01'}));

  STUDY.datasetinfo.condition = string('a');
  STUDY.name = string('one');
  STUDY.task = string('task');
  STUDY.notes = string('notes');
  STUDY.design(1).name = string('design');
  loaded = reload_study(STUDY, folder);
  assert(isequal(loaded.subject, {'S01'}));
  STUDY.datasetinfo.subject = string(missing);
  loaded = reload_study(STUDY, folder);
  assert(isequal(loaded.datasetinfo.subject, ''));

  for k = 2:4
    ALLEEG(k) = pop_saveset(EEG, 'filename', sprintf('data%d.set', k), 'filepath', folder);
  end
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'four', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01' 'condition' 'a' 'group' 'g1'} ...
                 {'index' 2 'subject' 'S01' 'condition' 'b' 'group' 'g1'} ...
                 {'index' 3 'subject' 'S02' 'condition' 'a' 'group' 'g2'} ...
                 {'index' 4 'subject' 'S02' 'condition' 'b' 'group' 'g2'}});
  STUDY = std_makedesign(STUDY, ALLEEG, 1, 'variable1', 'condition', 'variable2', '');
  reference = reload_study(STUDY, folder);
  assert(isequal(reference.design(1).cases.value, {'S01', 'S02'}));
  for k = 1:4
    STUDY.datasetinfo(k).subject = string(STUDY.datasetinfo(k).subject);
    STUDY.datasetinfo(k).condition = string(STUDY.datasetinfo(k).condition);
    STUDY.datasetinfo(k).group = string(STUDY.datasetinfo(k).group);
  end
  loaded = reload_study(STUDY, folder);
  for field = {'datasetinfo', 'subject', 'condition', 'group', 'design'}
    assert(isequaln(loaded.(field{1}), reference.(field{1})), field{1});
  end

  sessions = string({'01', '02'});
  [STUDY.datasetinfo.session] = deal(sessions(1), sessions(2), sessions(1), sessions(2));
  loaded = reload_study(STUDY, folder);
  assert(isequal(loaded.session, sessions));
end

function loaded = reload_study(STUDY, folder)
  save('-v7.3', fullfile(folder, 'str.study'), 'STUDY');
  loaded = pop_loadstudy('filename', 'str.study', 'filepath', folder);
end
