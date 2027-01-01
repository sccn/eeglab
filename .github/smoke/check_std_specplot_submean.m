% A singleton design cell must not expand to match a larger cell.
if ~exist('OCTAVE_VERSION', 'builtin')
  base = pop_select(EEGep, 'trial', 1:3);
  names = {'S01', 'S02', 'S03', 'S04'};
  conditions = 'abba';
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  commands = {};
  for s = 1:4
    eeg = base;
    eeg.icaact = [];
    x = circshift(double(base.data), s-1, 1) * (1+0.3*s);
    if conditions(s) == 'b', x = 2*x + s*circshift(x, s, 2); end
    eeg.data = x;
    eeg.subject = names{s};
    eeg.condition = conditions(s);
    eeg.group = '';
    filename = [names{s} '.set'];
    pop_saveset(eeg, 'filename', filename, 'filepath', folder);
    commands{s} = {'index', s, 'load', fullfile(folder, filename)};
  end
  [STUDY, ALLEEG] = std_editset([], [], 'commands', commands);
  design = {'variable1', 'condition', 'values1', {'a', 'b'}};
  STUDY = std_makedesign(STUDY, ALLEEG, 1, design{:});
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {'Pz', 'Cz'}, ...
    'spec', 'on', 'interp', 'off', 'recompute', 'on');

  pz = {'channels', {'Pz'}, 'noplot', 'on'};
  both = {'channels', {'Pz', 'Cz'}, 'noplot', 'on'};
  average = [both {'averagechan', 'on'}];
  subtract = {'subtractsubjectmean', 'on'};
  for selection = {[1 2], 1:4, 1:3, [1 4 2]}
    subjects = names(selection{1});
    STUDY = std_makedesign(STUDY, ALLEEG, 1, design{:}, 'subjselect', subjects);
    [~, raw, freqs] = std_specplot(STUDY, ALLEEG, pz{:}, 'subtractsubjectmean', 'off');
    counts = [sum(conditions(selection{1}) == 'a'), sum(conditions(selection{1}) == 'b')];
    assert(isequal([size(raw{1}, 2), size(raw{2}, 2)], counts));
    if counts(1) == counts(2)
      [~, centered] = std_specplot(STUDY, ALLEEG, pz{:}, subtract{:});
      baseline = (raw{1} + raw{2}) / 2;
      for k = 1:2
        assert(isequal(centered{k}, raw{k} - baseline));
      end
      continue
    end

    cases = {pz};
    if counts(1) == 1
      trials = [pz {'singletrials', 'on'}];
      [~, uncentered] = std_specplot(STUDY, ALLEEG, trials{:});
      [~, centered] = std_specplot(STUDY, ALLEEG, trials{:}, subtract{:});
      assert(size(uncentered{1}, 2) ~= size(uncentered{2}, 2));
      baseline = (mean(uncentered{1}, 2) + mean(uncentered{2}, 2)) / 2;
      for k = 1:2
        assert(isequal(centered{k}, uncentered{k} - baseline));
      end
      narrow = [average {'freqrange', freqs([2 2])}];
      [~, ~, limited] = std_specplot(STUDY, ALLEEG, narrow{:});
      assert(numel(limited) == 1);
      cases = {pz, both, average, narrow};
    end
    for k = 1:numel(cases)
      message = '';
      try
        std_specplot(STUDY, ALLEEG, cases{k}{:}, subtract{:});
      catch err
        message = err.message;
      end
      assert(strcmp(message, 'subtractsubjectmean requires matching subject counts across design cells'));
    end
  end
end
