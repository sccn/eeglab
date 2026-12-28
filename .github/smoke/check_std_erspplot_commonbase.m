% A common channel ERSP baseline follows subjects across design cells.
if ~exist('OCTAVE_VERSION', 'builtin')
  check_commonbase(EEGep);
end

function check_commonbase(EEGep)
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  subjects = {'S2', 'S1', 'S1'};
  conditions = {'a', 'a', 'b'};
  gains = [2 1 3];
  for k = 1:3
    EEG = EEGep;
    EEG.data = EEG.data * gains(k);
    EEG = eeg_checkset(EEG);
    A(k) = pop_saveset(EEG, 'filename', [subjects{k} conditions{k} '.set'], 'filepath', folder);
    commands{k} = {'index' k 'subject' subjects{k} 'condition' conditions{k} 'group' ['g' subjects{k}]};
  end
  [S, A] = std_editset([], A, 'name', 'commonbase', 'updatedat', 'off', 'commands', commands);
  S.filepath = folder;
  S = pop_statparams(S, 'singletrials', 'off', 'condstats', 'off', 'groupstats', 'off');
  design = {'variable1', 'condition', 'values1', {'a', 'b'}, 'variable2', ''};
  S = std_makedesign(S, A, 1, design{:}, 'subjselect', {'S2', 'S1'});
  [S, A] = std_precomp(S, A, {}, 'savetrials', 'on', 'recompute', 'on', 'interp', 'off', ...
    'ersp', 'on', 'itc', 'off', 'erspparams', {'cycles', 0, 'nfreqs', 10, ...
    'ntimesout', 10, 'freqs', [4 64], 'baseline', 0});

  for channels = {{'Pz'}, {'Pz', 'Cz'}}
    opts = {'channels', channels{1}, 'averagechan', 'off', 'noplot', 'on'};
    alone = std_makedesign(S, A, 1, design{:}, 'subjselect', {'S1'});
    [~, solo] = std_erspplot(alone, A, opts{:}, 'subbaseline', 'on');
    for order = {{'S2', 'S1'}, {'S1', 'S2'}}
      S = std_makedesign(S, A, 1, design{:}, 'subjselect', order{1});
      [~, power, times, ~, ~, ~, ~, info] = std_readdata(S, A, 'channels', channels{1}, 'datatype', 'ersp');
      assert(isequal({info{1}.subject}, order{1}) && isequal({info{2}.subject}, {'S1'}));
      % Keep an explicit channel dimension for the reference calculation.
      nchan = numel(channels{1});
      a = reshape(double(power{1}), 10, 10, nchan, 2);
      b = reshape(double(power{2}), 10, 10, nchan, 1);
      s1 = find(strcmp(order{1}, 'S1'));
      for mode = {'off', 'on'}
        ba = mean(a(:, times < 0, :, :), 2);
        bb = mean(b(:, times < 0, :), 2);
        if strcmp(mode{1}, 'on')
          bb = (ba(:, :, :, s1) + bb) / 2;
          ba(:, :, :, s1) = bb;
        end
        [S, d] = std_erspplot(S, A, opts{:}, 'subbaseline', mode{1});
        assert(isequal(cellfun(@(x) size(x, 3 + (nchan > 1)), d(:))', [2 1]));
        check_db(d{1}, 10*log10(a ./ ba));
        check_db(d{2}, 10*log10(b ./ bb));
        if strcmp(mode{1}, 'on')
          da = reshape(d{1}, 10, 10, nchan, 2);
          check_db(da(:, :, :, s1), solo{1});
          check_db(d{2}, solo{2});
          assert(~isempty(S.cache));
          [~, cached] = std_erspplot(S, A, opts{:}, 'subbaseline', 'on');
          assert(isequal(d, cached));
        end
      end
    end
  end

  % Equal counts, but a different person in each group.
  S = std_makedesign(S, A, 1, 'variable1', 'group', 'values1', {'gS1', 'gS2'}, 'variable2', '');
  [~, own] = std_erspplot(S, A, 'channels', {'Pz'}, 'noplot', 'on', 'subbaseline', 'off');
  [~, shared] = std_erspplot(S, A, 'channels', {'Pz'}, 'noplot', 'on', 'subbaseline', 'on');
  assert(numel(shared) == 2);
  for k = 1:2
    check_db(shared{k}, own{k});
  end

  % Without IDs the low level function cannot align unequal subject counts.
  t = [-300 -200 -100 100 200];
  x = [1 2 3 6 8];
  y = [2 4 6 10 12];
  a = cat(3, x, 2*x);
  b = cat(3, y, 3*y, 5*y);
  for counts = [1 2; 2 1; 2 3]'
    data = {a(:, :, 1:counts(1)), b(:, :, 1:counts(2))};
    try
      newtimefbaseln(data, t, 'baseline', 0, 'commonbase', 'on', 'singletrials', 'off');
      error('Expected a subject count error');
    catch err
      assert(strcmp(err.identifier, 'newtimefbaseln:SubjectCount'));
      assert(contains(err.message, mat2str(counts')));
    end
  end
end

function check_db(actual, expected)
  assert(numel(actual) == numel(expected));
  assert(max(abs(double(actual(:)) - double(expected(:)))) < 1e-5);
end
