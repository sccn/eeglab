% Pool sessions along trials, including cells with just one selected trial.
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
labels = {'Fz', 'Cz'};
chanorder = 1;
parameters = {'baseline', NaN};
designvar = struct('label', 'kind', 'value', {{'rare'}});
for ext = {'.dattimef', '.daterp', '.datspec'}
  isTF = strcmp(ext{1}, '.dattimef');
  % Selected trial counts and the session stored as double (0 for neither).
  cases = [3 2 0; 3 2 1; 3 2 2];
  if isTF, cases = [cases; 3 3 0; 1 2 0; 2 1 0; 1 1 0; 0 3 0]; end
  for testCase = cases'
    counts = testCase(1:2);
    expected = [];
    ids = [];
    for s = 1:2
      n = max(2, counts(s));
      trials = (s-1)*3 + (1:n);
      trialinfo = struct('kind', 'often', 'id', num2cell(trials));
      for k = 1:counts(s), trialinfo(k).kind = 'rare'; end
      ids = [ids trials(1:counts(s))];
      times = 1:5;
      freqs = 1:4;
      for c = 1:2
        x = reshape(single(EEGep.data(c, 1:20, trials)), 4, 5, n);
        % Division by three gives values that lose precision in single.
        if s == testCase(3), x = double(x) / 3; end
        if isTF
          values = complex(x, -x);
        else
          values = reshape(x(:, 1, :), 4, n);
          times = 1:4;
        end
        if c == 1, chan1 = values; else chan2 = values; end
      end
      files{s} = fullfile(folder, [num2str(s) ext{1}]);
      save('-v6', files{s}, 'chan1', 'chan2', 'labels', 'chanorder', 'trialinfo', 'parameters', 'times', 'freqs');
      if isTF
        selected = cat(4, chan1(:, :, 1:counts(s)), chan2(:, :, 1:counts(s)));
      else
        selected = cat(3, chan1, chan2);
      end
      selected = double(selected);
      if s == 1, expected = selected; else expected = cat(2 + isTF, expected, selected); end
    end
    for nc = 1:2
      args = {'channels', labels(1:nc), 'designvar', designvar};
      [d, ~, ~, ~, ~, info] = std_readfile(files, args{:});
      if isTF, ref = expected(:, :, :, 1:nc); else ref = expected(:, :, 1:nc); end
      assert(isa(d{1}, 'double') && isequal(d{1}, ref));
      assert(isequal([info{1}.id], ids));
      if isTF
        base = {fullfile(folder, '1'), fullfile(folder, '2')};
        assert(isequal(std_readfile(base, 'measure', 'timef', args{:}), d));
      end
    end
  end
end

if ~exist('OCTAVE_VERSION', 'builtin')
  relDiff = @(a,b) max(abs(double(a(:)) - double(b(:)))) / max(abs(double(b(:))));
  chans = {EEGep.chanlocs.labels};
  cz = find(strcmpi(chans, 'Cz'));
  for n = [3 2]
    params = {'nfreqs', 8, 'ntimesout', 20};
    if n == 3, params = [params {'baseline', NaN}]; end
    [S, D] = makeStudy(EEGep, fullfile(folder, sprintf('sessions%d', n)), [3 n], false, params);
    [R, A] = makeStudy(EEGep, fullfile(folder, sprintf('runs%d', n)), [3 n], true, params);
    S = std_precomp(S, D, 'components', 'ersp', 'on', 'itc', 'on', 'recompute', 'on', 'erspparams', params);
    S = std_createclust(S, D, 'clusterind', mod(0:numel(S.cluster(1).comps)-1, 2), 'algorithm', {'manual'});
    bySession = std_makedesign(S, D, 1, 'variable1', 'session', 'values1', {1, 2}, ...
      'vartype1', 'categorical', 'subjselect', S.subject);
    for dtype = {'ersp', 'itc'}
      args = {'design', 1, 'datatype', dtype{1}};
      [~, separate] = std_readdata(bySession, D, args{:}, 'channels', {'Cz'});
      [~, pooled, t] = std_readdata(S, D, args{:}, 'channels', {'Cz'});
      assert(isequal(size(pooled{2}), [8 20 2]) && size(pooled{2}, 2) == numel(t));
      [~, runs] = std_readdata(R, A, args{:}, 'channels', {'Cz'});
      for k = 1:2
        assert(relDiff(pooled{k}, runs{k}) < 1e-5);
      end
      for subject = 1:2
        z = [];
        for s = 1:2
          file = fullfile(S.filepath, sprintf('S%02d_ses-%02d.dattimef', subject, s));
          saved = load('-mat', file);
          tf = double(saved.(sprintf('chan%d', cz)));
          assert(relDiff(separate{s}(:, :, subject), averageTF(tf, dtype{1})) < 1e-5);
          z = cat(3, z, tf(:, :, strcmp({saved.trialinfo.kind}, 'rare')));
        end
        assert(relDiff(pooled{2}(:, :, subject), averageTF(z, dtype{1})) < 1e-5);
      end
      for singleTrials = {'off', 'on'}
        cases = 2;
        if strcmp(singleTrials{1}, 'on'), cases = 2*(3+n); end
        opts = [args {'singletrials', singleTrials{1}}];
        [~, one] = std_readdata(S, D, opts{:}, 'channels', {'Cz'});
        [~, allChans] = std_readdata(S, D, opts{:}, 'channels', chans);
        [~, comps] = std_readdata(S, D, opts{:}, 'clusters', 2);
        assert(isequal(size(one{2}), [8 20 cases]));
        assert(isequal(size(allChans{2}), [8 20 32 cases]));
        assert(relDiff(one{2}, allChans{2}(:, :, cz, :)) < 1e-5);
        assert(isequal(size(comps{2}), [8 20 2*cases]));
      end
    end
  end

  % Issue 1294: two conditions, unequal trials per session and no events.
  D = [];
  counts = [11 19 15 17];
  for k = 1:4
    E = pop_select(EEGep, 'channel', {'Fz', 'Cz', 'Pz'}, 'trial', sum(counts(1:k-1)) + (1:counts(k)));
    E.event = []; E.urevent = []; E.epoch = [];
    E.subject = 'S01';
    E.condition = sprintf('c%d', 1 + mod(k-1, 2));
    E.session = ceil(k/2);
    E = pop_saveset(eeg_checkset(E), 'filename', sprintf('data%d.set', k), 'filepath', folder);
    if isempty(D), D = E; else D(k) = E; end
    cmds{k} = {'index', k, 'subject', E.subject, 'session', E.session, 'condition', E.condition};
  end
  [S, D] = std_editset([], D, 'name', 'unequal', 'updatedat', 'off', 'commands', cmds, 'filepath', folder);
  S = std_makedesign(S, D, 1, 'variable1', 'condition', 'values1', {'c1', 'c2'}, 'subjselect', S.subject);
  S = std_precomp(S, D, 'channels', 'recompute', 'on', 'savetrials', 'on', 'interp', 'off', ...
    'ersp', 'on', 'itc', 'on', 'erspparams', {'cycles', 0, 'nfreqs', 8, 'ntimesout', 10, 'freqs', [5 20], 'baseline', NaN});
  for dtype = {'ersp', 'itc'}
    [~, d] = std_readdata(S, D, 'channels', {'Cz'}, 'design', 1, 'datatype', dtype{1}, 'singletrials', 'on');
    assert(isequal(size(d{1}), [8 10 26]) && isequal(size(d{2}), [8 10 36]));
  end
end
clear cleanup

function result = averageTF(z, dtype)
  if strcmp(dtype, 'ersp')
    result = mean(abs(z).^2, 3);
  else
    result = abs(mean(z ./ abs(z), 3));
  end
end

function [S, D] = makeStudy(EEGep, folder, counts, runs, params)
  mkdir(folder);
  D = [];
  names = {'S01', 'S01', 'S02', 'S02'};
  for k = 1:4
    E = pop_select(EEGep, 'trial', (k-1)*12 + (1:12));
    for e = 1:numel(E.event)
      E.event(e).kind = fastif(E.event(e).epoch <= counts(mod(k-1, 2)+1), 'rare', 'often');
    end
    E.subject = names{k};
    E.session = 1 + ~runs * mod(k-1, 2);
    E.run = 1 + runs * mod(k-1, 2);
    E = pop_saveset(eeg_checkset(E), 'filename', sprintf('part%d.set', k), 'filepath', folder);
    if isempty(D), D = E; else D(k) = E; end
    cmds{k} = {'index', k, 'subject', E.subject, 'session', E.session, 'run', E.run, 'comps', 1:4};
  end
  [S, D] = std_editset([], D, 'name', 'sessions', 'updatedat', 'off', 'commands', cmds);
  S.filepath = folder;
  S = std_makedesign(S, D, 1, 'variable1', 'kind', 'values1', {'often', 'rare'}, 'subjselect', S.subject);
  S = std_precomp(S, D, {}, 'ersp', 'on', 'itc', 'on', 'recompute', 'on', 'erspparams', params);
end
