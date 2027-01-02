% Independent ICAs contribute their own component means, once per subject.
if ~exist('OCTAVE_VERSION', 'builtin')
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  epochs = {1:17, 18:37};
  cmds = cell(1, 2);
  for k = 1:2
    part = pop_select(EEGep, 'trial', epochs{k});
    if k == 2
      r = [cos(.4) -sin(.4); sin(.4) cos(.4)];
      part.icaweights(1:2,:) = r * part.icaweights(1:2,:);
      part.icawinv = pinv(part.icaweights * part.icasphere);
      part.icaact = [];
      part = eeg_checkset(part, 'ica');
    end
    part = pop_saveset(part, 'filename', sprintf('c%d.set', k), 'filepath', folder);
    if k == 1, ALLEEG = part; else, ALLEEG(k) = part; end
    cmds{k} = {'index', k, 'subject', 'S01', 'session', k, 'condition', 'c1', 'comps', [3 5 8]};
  end
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'split', 'updatedat', 'off', 'commands', cmds);
  STUDY.filepath = folder;
  STUDY = std_makedesign(STUDY, ALLEEG, 1, 'variable1', '');
  STUDY = pop_statparams(STUDY, 'singletrials', 'off', 'condstats', 'off', 'groupstats', 'off');
  STUDY = std_precomp(STUDY, ALLEEG, 'components', 'recompute', 'on', 'savetrials', 'on', ...
    'scalp', 'on', 'erp', 'on', 'spec', 'on', 'specparams', {'specmode', 'fft'}, ...
    'ersp', 'on', 'itc', 'on', 'erspparams', {'nfreqs', 8, 'ntimesout', 20, 'baseline', 0});
  STUDY.cluster(2) = STUDY.cluster(1);
  STUDY.cluster(2).sets = [1 1 2];
  STUDY.cluster(2).comps = [3 5 8];
  opts = {'clusters', 2, 'noplot', 'on'};
  for k = 1:2
    base = fullfile(folder, ['S01_ses-' std_sessionstr(k) '.ica']);
    sp = load('-mat', [base 'spec']);
    er = load('-mat', [base 'erp']);
    tf = load('-mat', [base 'timef']);
    for j = find(STUDY.cluster(1).sets(1,:) == k)
      field = sprintf('comp%d', STUDY.cluster(1).comps(j));
      spectra(:,j) = mean(double(sp.(field)), 2);
      erps(:,j) = mean(double(er.(field)), 2);
      z = double(tf.(field));
      powerTF(:,:,j) = mean(abs(z).^2, 3);
      coherence(:,:,j) = abs(mean(z ./ abs(z), 3));
    end
  end
  ix = [1 2 6];
  closeTo = @(x,y) isequal(size(x), size(y)) && max(abs(double(x(:)) - double(y(:)))) < 1e-3;
  [~, result] = std_specplot(STUDY, ALLEEG, opts{:});
  assert(closeTo(result{1}, mean(spectra(:,ix), 2)));
  [~, result] = std_readdata(STUDY, ALLEEG, 'clusters', 2, 'componentpol', 'off');
  assert(closeTo(result{1}, mean(erps(:,ix), 2)));
  [polStudy, result] = std_readdata(STUDY, ALLEEG, 'clusters', 2);
  assert(closeTo(result{1}, mean(erps(:,ix) .* polStudy.cluster(2).topopol(:)', 2)));
  bySession = std_makedesign(STUDY, ALLEEG, 1, 'variable1', 'session', 'values1', {1 2});
  [~, result] = std_specplot(bySession, ALLEEG, opts{:});
  assert(closeTo(result{1}, mean(spectra(:,1:2), 2)) && closeTo(result{2}, spectra(:,6)));
  for j = 1:3
    [~, result] = std_readdata(STUDY, ALLEEG, 'clusters', 2, 'datatype', 'spec', 'component', j);
    assert(closeTo(result{1}, spectra(:,ix(j))));
  end
  db = 10*log10(powerTF ./ mean(powerTF(:,tf.times < 0,:), 2));
  for mode = {'on', 'off'}
    [~, result] = std_erspplot(STUDY, ALLEEG, opts{:}, 'subbaseline', mode{1});
    assert(closeTo(result{1}, mean(db(:,:,ix), 3)));
    [~, splitTF] = std_erspplot(bySession, ALLEEG, opts{:}, 'subbaseline', mode{1});
    assert(closeTo(splitTF{1}, mean(db(:,:,1:2), 3)) && closeTo(splitTF{2}, db(:,:,6)));
    [~, result] = std_erspplot(STUDY, ALLEEG, opts{:}, 'datatype', 'itc', 'subbaseline', mode{1});
    assert(closeTo(result{1}, mean(coherence(:,:,ix), 3)));
  end
  refused = false;
  try
    std_readdata(STUDY, ALLEEG, 'clusters', 2, 'datatype', 'spec', 'singletrials', 'on');
  catch err
    refused = contains(err.message, 'S01') && contains(err.message, 'single trial');
  end
  assert(refused);
  pre = std_preclust(STUDY, ALLEEG, 1, {'spec' 'npca' 3});
  expected = runpca(double(single(spectra)), 3, 1)';
  expected = expected / std(expected(:,1));
  assert(closeTo(abs(pre.etc.preclust.preclustdata), abs(expected)));
  % Cache an ordinary pooled read under the old key, then restore the split parent.
  shared = STUDY;
  shared.cluster(1).sets = repmat([1; 2], 1, 3);
  shared.cluster(1).comps = [3 5 8];
  shared.cluster(2) = shared.cluster(1);
  [shared, pooled] = std_specplot(shared, ALLEEG, opts{:});
  assert(closeTo(pooled{1}, (17*spectra(:,1:3) + 20*spectra(:,4:6))/37));
  shared.cluster = STUDY.cluster;
  [cached, first, ~, ~, ~, ~, ~, ~, labels] = std_readdata(shared, ALLEEG, 'clusters', 2, 'datatype', 'spec');
  assert(closeTo(first{1}, mean(spectra(:,ix),2)));
  assert(isequal(labels{1}.comps, [3 5 8]) && strcmp(labels{1}.key, 'S01'));
  [again, second] = std_readdata(cached, ALLEEG, 'clusters', 2, 'datatype', 'spec');
  assert(isequal(first, second) && numel(again.cache) == numel(cached.cache));
  one = bySession;
  one.cluster(2).sets = [1 1];
  one.cluster(2).comps = [3 5];
  [~, result] = std_specplot(one, ALLEEG, opts{:});
  assert(closeTo(result{1}, mean(spectra(:,1:2),2)) && isempty(result{2}));

  % Two independent decompositions saved together in a single measure file.
  same = STUDY;
  same.datasetinfo(2).session = 1;
  same.cluster(2).sets = [1 2];
  same.cluster(2).comps = [3 3];
  same = std_precomp(same, ALLEEG, 'components', 'recompute', 'on', 'savetrials', 'on', ...
    'spec', 'on', 'specparams', {'specmode', 'fft'});
  [~, separate] = std_readdata(same, ALLEEG, 'clusters', 2, 'datatype', 'spec', 'componentmean', 'off');
  assert(closeTo(separate{1}, spectra(:,[1 4])));
  % A file without usable dataset indices cannot safely separate decompositions.
  file = fullfile(folder, 'S01.icaspec');
  saved = load('-mat', file);
  saved.trialinfo(1).index = 99;
  save(file, '-struct', 'saved', '-mat');
  refused = false;
  try
    std_readdata(same, ALLEEG, 'clusters', 2, 'datatype', 'spec');
  catch err
    refused = contains(err.message, 'Recompute') && contains(err.message, 'S01');
  end
  assert(refused);
  check_pairs(EEGep, folder);
end

function check_pairs(EEGep, folder)
  names = {'A','B','C','D'};
  for k = 1:8
    session = 1 + mod(k-1,2);
    subject = names{ceil(k/2)};
    part = pop_select(EEGep, 'trial', k+(1:12));
    if session == 2
      part.icaweights([1 2],:) = part.icaweights([2 1],:);
      part.icawinv = pinv(part.icaweights * part.icasphere);
      part.icaact = [];
      part = eeg_checkset(part, 'ica');
    end
    part.subject = subject;
    part.session = session;
    part = eeg_checkset(part);
    A(k) = pop_saveset(part, 'filename', sprintf('pair%d.set', k), 'filepath', folder);
    commands{k} = {'index', k, 'subject', subject, 'session', session, 'comps', 3};
  end
  [S, A] = std_editset([], A, 'name', 'pairs', 'updatedat', 'off', 'commands', commands);
  S.filepath = folder;
  S = std_makedesign(S, A, 1, 'variable1', 'session', 'values1', {1 2}, 'variable2', '');
  S.design(1).variable(1).pairing = 'on';
  S = std_precomp(S, A, 'components', 'recompute', 'on', 'savetrials', 'on', ...
    'spec', 'on', 'specparams', {'specmode', 'fft'});
  assert(isequal(S.cluster(1).sets, 1:8));
  S.cluster(2) = S.cluster(1);
  S.cluster(2).sets = [2 3 5 6 7 8];
  S.cluster(2).comps = repmat(3, 1, 6);
  opts = {'clusters', 2, 'noplot', 'on', 'condstats', 'on', 'method', 'param', 'alpha', NaN};
  msg = evalc('[~, curves, ~, ~, p] = std_specplot(S, A, opts{:});');
  assert(contains(msg, 'A (missing cells 1)') && contains(msg, 'B (missing cells 2)'));
  assert(isequal(cellfun(@(x)size(x,2),curves(:)), [3; 3]));
  [~, ~, expected] = statcond({curves{1}(:,2:3); curves{2}(:,2:3)}, 'method', 'param', 'paired', 'on');
  assert(isequaln(p{1}, expected));
  S.cluster(2).sets = [2 3 5 6];
  S.cluster(2).comps = repmat(3, 1, 4);
  S.cache = [];
  msg = evalc('[~, curves, ~, ~, p] = std_specplot(S, A, opts{:});');
  assert(isempty(p) && contains(msg, 'Fewer than two paired cases'));
  assert(isequal(cellfun(@(x)size(x,2),curves(:)), [2; 2]));
end
