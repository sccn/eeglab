% A common channel and cluster ERSP baseline follows subjects across design cells.
if ~exist('OCTAVE_VERSION', 'builtin')
  check_commonbase(EEGep);
  EEG20 = pop_select(EEGep, 'trial', 1:20);
  first = check_cluster(EEG20, 5, 2);
  second = check_cluster(EEG20, 50, 2);
  assert(isequal(first, second));
  check_cluster(EEG20, 5, 3);
  check_cluster(EEG20, 5, 1);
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

  % S2 has no recording for condition b. Keep both design axes even for S2 alone.
  S = std_makedesign(S, A, 1, design{1:4}, 'variable2', 'group', 'values2', {'gS1', 'gS2'});
  opts = {'channels', {'Pz'}, 'noplot', 'on'};
  readopts = {'channels', {'Pz'}, 'datatype', 'ersp'};
  [~, power, times, freqs, ~, ~, sets] = std_readdata(S, A, readopts{:});
  [~, ~, ~, ~, ~, ~, sets8, info] = std_readdata(S, A, readopts{:});
  assert(isequal(sets, {2 1; 3 []}) && isequal(sets8, sets));
  assert(isequal({info{1}.subject info{2}.subject info{3}.subject}, {'S1' 'S1' 'S2'}));
  assert(isempty(info{2,2}));
  [~, itc] = std_itcplot(S, A, opts{:});
  assert(isequal(cellfun(@isempty, itc), [0 0; 0 1]));
  for mode = {'off', 'on'}
    base = cellfun(@(x) mean(double(x(:, times < 0)), 2), power(1:3), 'UniformOutput', false);
    if strcmp(mode{1}, 'on')
      base{1} = (base{1} + base{2}) / 2;
      base{2} = base{1};
    end
    args = [opts {'subbaseline', mode{1}}];
    [S, d, t, f] = std_erspplot(S, A, args{:});
    assert(isequal(t, times) && isequal(f, freqs));
    assert(isequal(cellfun(@isempty, d), [0 0; 0 1]));
    for k = 1:3
      assert(isequal(size(d{k}), [10 10]) && all(isfinite(d{k}(:))));
      check_db(d{k}, 10*log10(double(power{k}) ./ base{k}));
    end
    [~, cached] = std_erspplot(S, A, args{:});
    assert(isequal(d, cached));
    [~, solo, t, f] = std_erspplot(S, A, args{:}, 'subject', 'S2');
    assert(isequal(t, times) && isequal(f, freqs));
    assert(isequal(cellfun(@isempty, solo), [1 0; 1 1]));
    check_db(solo{1,2}, d{1,2});
  end

  % Average trials in linear power even when S2's group comes second.
  S = pop_statparams(S, 'singletrials', 'on', 'condstats', 'off', 'groupstats', 'off');
  p = double(power{1,2});
  expected = 10*log10(p ./ mean(p(:, times < 0), 2));
  for groups = {{'gS1', 'gS2'}, {'gS2', 'gS1'}}
    S = std_makedesign(S, A, 1, design{1:4}, 'variable2', 'group', 'values2', groups{1});
    col = find(strcmp(groups{1}, 'gS2'));
    for mode = {'off', 'on'}
      [~, solo, t, f] = std_erspplot(S, A, opts{:}, 'subject', 'S2', 'subbaseline', mode{1});
      assert(isequal(t, times) && isequal(f, freqs));
      assert(isequal(size(solo), [2 2]) && nnz(~cellfun(@isempty, solo)) == 1);
      assert(isequal(size(solo{1,col}), [10 10]));
      check_db(solo{1,col}, expected);
    end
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

function s1 = check_cluster(EEGep, gain, nS2)
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  subjects = {'S1', 'S1', 'S2', 'S2'};
  conditions = {'a', 'b', 'a', 'b'};
  gains = [1 3 2 gain];
  counts = [2 2 nS2 nS2];
  order = 1:4;
  if nS2 == 1 % S2 lacks condition b and comes first in a.
    order = [3 1 2];
    counts(:) = 1;
  end
  for k = 1:numel(order)
    j = order(k);
    EEG = EEGep;
    EEG.data = EEG.data * gains(j);
    EEG.icaact = [];
    if j > 2
      EEG.icaweights = flipud(EEG.icaweights);
      EEG.icawinv = fliplr(EEG.icawinv);
    end
    EEG = eeg_checkset(EEG);
    A(k) = pop_saveset(EEG, 'filename', [subjects{j} conditions{j} '.set'], 'filepath', folder);
    commands{k} = {'index' k 'subject' subjects{j} 'condition' conditions{j} ...
      'group' ['g' subjects{j}(2)] 'comps' 1:counts(j)};
  end
  [S, A] = std_editset([], A, 'name', 'clusterbase', 'updatedat', 'off', 'commands', commands);
  S.filepath = folder;
  assert(size(S.cluster(1).sets, 2) == sum(counts([1 3])));
  S = pop_statparams(S, 'singletrials', 'off', 'condstats', 'off', 'groupstats', 'off');
  design = {'variable1', 'condition', 'values1', {'a', 'b'}};
  S = std_makedesign(S, A, 1, design{:}, 'variable2', '', 'subjselect', {'S2', 'S1'});
  opts = {'savetrials', 'on', 'recompute', 'on', 'interp', 'off', 'ersp', 'on', ...
    'itc', 'off', 'erspparams', {'cycles', 0, 'nfreqs', 10, 'ntimesout', 10, 'freqs', [4 64], 'baseline', 0}};
  [S, A] = std_precomp(S, A, 'components', opts{:});
  cluster = {'clusters', 1};
  [~, power, times, ~, ~, ~, ~, info] = std_readdata(S, A, cluster{:}, 'datatype', 'ersp');
  [~, d] = std_erspplot(S, A, cluster{:}, 'noplot', 'on', 'subbaseline', 'on');
  if nS2 == 1
    assert(isequal({info{1}.subject}, {'S2', 'S1'}) && isequal({info{2}.subject}, {'S1'}));
    assert(size(d{1}, 3) == 2 && size(d{2}, 3) == 1);
    a = double(power{1}(:, :, 1));
    check_db(d{1}(:, :, 1), 10*log10(a ./ mean(a(:, times < 0), 2)));
    check_pair(power{1}(:, :, 2), power{2}, times, d{1}(:, :, 2), d{2});
    return;
  end
  check_pair(power{1}, power{2}, times, d{1}, d{2});

  S = std_makedesign(S, A, 1, design{:}, 'variable2', 'group', 'values2', {'g1', 'g2'});
  [S, A] = std_precomp(S, A, {'Pz'}, opts{:});
  s1 = {};
  for target = {{'channels', {'Pz'}}, cluster}
    [~, power, times] = std_readdata(S, A, target{1}{:}, 'datatype', 'ersp');
    [~, d] = std_erspplot(S, A, target{1}{:}, 'noplot', 'on', 'subbaseline', 'on');
    if strcmp(target{1}{1}, 'clusters')
      assert(isequal(cellfun(@(x) size(x, 3), d(:))', counts));
    end
    for g = 1:2
      check_pair(power{1,g}, power{2,g}, times, d{1,g}, d{2,g});
    end
    s1 = [s1 d(:,1)];
  end
end

function check_pair(a, b, times, da, db)
  a = double(a);
  b = double(b);
  base = (mean(a(:, times < 0, :), 2) + mean(b(:, times < 0, :), 2)) / 2;
  check_db(da, 10*log10(a ./ base));
  check_db(db, 10*log10(b ./ base));
end
