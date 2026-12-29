% With no ERSP baseline, unequal subject counts must not affect power.
if ~exist('OCTAVE_VERSION', 'builtin')
  check_nobaseline(EEGep);
end

function check_nobaseline(EEGep)
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  subjects = {'S1', 'S2', 'S3', 'S1', 'S2'};
  conditions = {'a', 'a', 'a', 'b', 'b'};
  for k = 1:5
    EEG = EEGep;
    EEG.data = EEG.data * k;
    EEG = eeg_checkset(EEG);
    A(k) = pop_saveset(EEG, 'filename', [subjects{k} conditions{k} '.set'], 'filepath', folder);
    commands{k} = {'index' k 'subject' subjects{k} 'condition' conditions{k}};
  end
  [S, A] = std_editset([], A, 'name', 'nobaseline', 'updatedat', 'off', 'commands', commands);
  S.filepath = folder;
  S = pop_statparams(S, 'singletrials', 'off', 'condstats', 'off', 'groupstats', 'off');
  S = std_makedesign(S, A, 1, 'variable1', 'condition', 'values1', {'a', 'b'}, 'variable2', '');
  [S, A] = std_precomp(S, A, {'Pz'}, 'savetrials', 'on', 'recompute', 'on', 'interp', 'off', ...
    'ersp', 'on', 'itc', 'off', 'erspparams', {'cycles', 0, 'nfreqs', 10, ...
    'ntimesout', 10, 'freqs', [4 64], 'baseline', NaN});

  opts = {'channels', {'Pz'}, 'noplot', 'on'};
  [~, off, times, freqs] = std_erspplot(S, A, opts{:}, 'subbaseline', 'off');
  [~, on] = std_erspplot(S, A, opts{:}, 'subbaseline', 'on');
  assert(isequal(cellfun(@(x) size(x, 3), on(:))', [3 2]));
  assert(isequal(on, off));
  [~, f] = min(abs(freqs - 4));
  [~, t] = min(abs(times + 750));
  values = [squeeze(on{1}(f, t, :)); squeeze(on{2}(f, t, :))];
  assert(max(abs(double(values) - [21.779; 27.800; 31.322; 33.820; 35.759])) < 0.001);

  % Exercise the shared baseline routine directly with linear power.
  power = cellfun(@(x) 10.^(x/10), off([2 1]), 'uniformoutput', false);
  result = newtimefbaseln(power, times, 'baseline', NaN, 'commonbase', 'on', 'singletrials', 'off');
  assert(isequal(result, power));
end
