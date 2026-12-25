% Signed ERSP z scores must stay real for both channels and clusters.
if ~exist('OCTAVE_VERSION', 'builtin')
  EEGep = pop_select(EEGep, 'trial', 1:20);
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  ALLEEG = pop_saveset(EEGep, 'filename', 'S01.set', 'filepath', folder);
  ALLEEG(2) = pop_saveset(EEGep, 'filename', 'S02.set', 'filepath', folder);
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'basenorm', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
  STUDY.filepath = folder;
  STUDY = pop_statparams(STUDY, 'singletrials', 'off', 'condstats', 'off', 'groupstats', 'off');

  base = {'cycles', [3 0.5], 'nfreqs', 20, 'ntimesout', 60};
  opts = {'savetrials', 'on', 'recompute', 'on', 'interp', 'off', 'ersp', 'on', 'itc', 'off'};
  % Options, colorbar title, and two Cz values from the sample data.
  cases = {
    {'baseline', 0, 'basenorm', 'on'},                    'std.',               [0.0697414577007 20.2078838348]
    {'baseline', 0, 'basenorm', 'on', 'scale', 'abs'},    'std.',               []
    {'baseline', 0},                                      'dB',                 [0.0261698830873 3.88073444366]
    {'baseline', NaN, 'basenorm', 'on'},                  '10*log10(\muV^{2})', [30.1357002258 27.8325500488]
    {'baseline', NaN, 'basenorm', 'on', 'trialbase', 'full'}, 'std.',           []
  };
  for k = 1:size(cases, 1)
    STUDY.cache = [];
    [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {}, opts{:}, 'erspparams', [base cases{k, 1}]);
    [STUDY, d] = std_erspplot(STUDY, ALLEEG, 'channels', {'Cz'});
    ax = findall(gcf, 'type', 'axes');
    titles = arrayfun(@(a) get(get(a, 'title'), 'string'), ax, 'UniformOutput', false);
    close all
    assert(isequal(size(d{1}), [20 60 1 2]));
    assert(isreal(d{1}), 'Complex Cz ERSP in case %d', k);
    assert(any(strcmp(titles, cases{k, 2})), 'Unexpected Cz unit in case %d', k);
    expected = cases{k, 3};
    if ~isempty(expected)
      actual = [d{1}(5,10,1) d{1}(10,30,2)];
      assert(all(abs(actual - expected) <= 1e-5 * abs(expected)), 'Unexpected Cz values in case %d', k);
    end
    if k == 1
      zscores = d{1};
      assert(any(zscores(:) < 0));
      trials = pop_statparams(STUDY, 'singletrials', 'on');
      [~, ds] = std_erspplot(trials, ALLEEG, 'channels', {'Cz'}, 'noplot', 'on');
      assert(isreal(ds{1}));
    elseif k == 2
      assert(isequal(d{1}, zscores));
    end
  end

  STUDY.cache = [];
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', opts{:}, 'erspparams', [base cases{1, 1}]);
  STUDY = std_createclust(STUDY, ALLEEG, 'clusterind', mod(0:length(STUDY.cluster(1).comps)-1, 2), 'algorithm', {'manual'});
  [STUDY, dc] = std_erspplot(STUDY, ALLEEG, 'clusters', 2);
  ax = findall(gcf, 'type', 'axes');
  titles = arrayfun(@(a) get(get(a, 'title'), 'string'), ax, 'UniformOutput', false);
  close all
  assert(isreal(dc{1}));
  assert(any(strcmp(titles, 'std.')));
  STUDY = pop_statparams(STUDY, 'singletrials', 'on');
  [~, ds] = std_erspplot(STUDY, ALLEEG, 'clusters', 2, 'noplot', 'on');
  assert(isreal(ds{1}));
end
