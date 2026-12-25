% Session names retain the old padding, but never discard leading characters.
sessions = {1, '1', 12, 99, 'a', 'ab', 101, 'pre', 'day1am', []};
expected = {'01', '01', '12', '99', '0a', 'ab', '101', 'pre', 'day1am', '01'};
for k = 1:numel(sessions)
  assert(isequal(std_sessionstr(sessions{k}), expected{k}));
end

% Octave lacks datetime (std_savedat) and MATLAB figure handles (pop_studywizard).
if ~exist('OCTAVE_VERSION', 'builtin')
  outdir = tempname;
  mkdir(outdir);
  cleanup = onCleanup(@() rmdir(outdir, 's'));
  subjects = {'S01', 'S01', 'S02', 'S02'};
  scales = [1.1 1.2 1.3 1.4];
  ALLEEG = repmat(EEGep, 1, 4);
  for k = 1:4
    E = EEGep;
    E.data = E.data * scales(k);
    E.icaact = [];
    E = eeg_checkset(E);
    ALLEEG(k) = pop_saveset(E, 'filename', sprintf('data%d.set', k), 'filepath', outdir);
  end

  % The two text sessions used to overwrite each other's ERP files.
  labels = {{'day1am', 'day2am'}, {1, 2}};
  suffixes = {{'day1am', 'day2am'}, {'01', '02'}};
  filenames = {};
  for pass = 1:2
    sessions = labels{pass};
    for k = 1:4
      s = mod(k-1, 2) + 1;
      commands{k} = {'index' k 'subject' subjects{k} 'session' sessions{s}};
      filenames{end+1} = [subjects{k} '_ses-' suffixes{pass}{s} '.daterp'];
    end
    [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'ses', 'updatedat', 'off', 'commands', commands);
    [STUDY, ALLEEG] = std_checkset(STUDY, ALLEEG);
    STUDY = std_makedesign(STUDY, ALLEEG, 1, 'variable1', 'session', 'values1', sessions, ...
      'vartype1', 'categorical', 'subjselect', STUDY.subject);
    STUDY = std_precomp(STUDY, ALLEEG, {}, 'erp', 'on', 'recompute', 'on');
    files = dir(fullfile(outdir, '*.daterp'));
    assert(isequal(sort({files.name}), sort(filenames)));

    [~, erp] = std_readdata(STUDY, ALLEEG, 'channels', {ALLEEG(1).chanlocs(1).labels}, ...
      'datatype', 'erp', 'design', 1);
    assert(numel(erp) == 2);
    for s = 1:2
      assert(isequal(size(erp{s}), [EEGep.pnts 2]));
      for subject = 1:2
        k = 2*(subject-1) + s;
        ref = mean(ALLEEG(k).data(1,:,:), 3)';
        assert(max(abs(erp{s}(:,subject) - ref)) <= 1e-4 * max(abs(ref)));
      end
    end
  end
  clear cleanup

  % Both editors must store the same value in the dataset, STUDY and history.
  hdl = figure('visible', 'off');
  cleanup = onCleanup(@() delete(hdl));
  uicontrol(hdl, 'style', 'checkbox', 'tag', 'copy_to_dataset', 'value', 1);
  inputs = {'pre', '2', ' post ', '', 'i', 'inf', '1e2'};
  expected = {'pre', 2, 'post', [], 'i', 'inf', '1e2'};
  for editor = {@pop_study, @pop_studywizard}
    set(hdl, 'userdata', {ALLEEG, STUDY.datasetinfo, 1, {}, 0, [], struct()});
    for k = 1:numel(inputs)
      row = mod(k-1, 2) + 1;
      editor{1}('session', hdl, row, inputs{k});
      ud = get(hdl, 'userdata');
      assert(isequal(ud{1}(row).session, expected{k}));
      assert(isequal(ud{2}(row).session, expected{k}));
      assert(isequal(ud{4}{k}, {'index' row 'session' expected{k}}));
    end
  end
  clear cleanup
end
