% Keep the channel and component dimension for ERSP and ITC when a condition has one trial.
if ~exist('OCTAVE_VERSION', 'builtin')
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));

  subjNames = {'S01', 'S02', 'S03', 'S04'};
  ALLEEG = [];
  cmds = cell(1, 4);
  for s = 1:4
    sub = pop_select(EEGep, 'trial', (s - 1) * 12 + (1:12));
    sub.subject = subjNames{s};
    for e = 1:length(sub.event)
      sub.event(e).kind = 'often';
    end
    savedSet = pop_saveset(sub, 'filename', [subjNames{s} '.set'], 'filepath', folder);
    if isempty(ALLEEG), ALLEEG = savedSet; else ALLEEG(s) = savedSet; end
    cmds{s} = {'index', s, 'subject', subjNames{s}, 'comps', 1:4};
  end
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'onetrial', 'updatedat', 'off', 'commands', cmds);
  STUDY.filepath = folder;
  STUDY = pop_statparams(STUDY, 'singletrials', 'off', 'condstats', 'off', 'groupstats', 'off');

  chans = {ALLEEG(1).chanlocs.labels};
  czIdx = find(strcmpi(chans, 'Cz'), 1);
  tfParams = {'nfreqs', 8, 'ntimesout', 20, 'baseline', NaN};
  tol = 1e-3;
  relDiff = @(a, b) max(abs(double(a(:)) - double(b(:)))) / max(abs(double(b(:))));

  rareCases = {[1 1 1 1], [1 3 3 3], [2 2 2 2]};
  prevCounts = [0 0 0 0];
  for k = 1:numel(rareCases)
    counts = rareCases{k};
    for s = 1:4
      for e = 1:length(ALLEEG(s).event)
        ALLEEG(s).event(e).kind = fastif(ALLEEG(s).event(e).epoch <= counts(s), 'rare', 'often');
      end
      tfFile = fullfile(folder, [subjNames{s} '.dattimef']);
      if counts(s) ~= prevCounts(s) && exist(tfFile, 'file')
        delete(tfFile);
      end
    end
    STUDY = std_maketrialinfo(STUDY, ALLEEG);
    STUDY = std_makedesign(STUDY, ALLEEG, 1, 'variable1', 'kind', 'values1', {'often', 'rare'}, 'subjselect', subjNames);
    STUDY = std_precomp(STUDY, ALLEEG, {}, 'ersp', 'on', 'itc', 'on', 'recompute', 'off', 'erspparams', tfParams);

    expErsp = zeros(8, 20, 32, 4);
    expItc = zeros(8, 20, 32, 4);
    expSingleErsp = zeros(8, 20, 32, sum(counts));
    offset = 0;
    for s = 1:4
      saved = load('-mat', fullfile(folder, [subjNames{s} '.dattimef']));
      idx = find(strcmp({saved.trialinfo.kind}, 'rare'));
      assert(numel(idx) == counts(s));
      for c = 1:32
        tf = double(saved.(sprintf('chan%d', c))(:, :, idx));
        pow = abs(tf).^2;
        expErsp(:, :, c, s) = mean(pow, 3);
        expItc(:, :, c, s) = abs(mean(tf ./ abs(tf), 3));
        expSingleErsp(:, :, c, offset + (1:counts(s))) = pow;
      end
      offset = offset + counts(s);
    end

    [STUDY, dErsp] = std_readdata(STUDY, ALLEEG, 'channels', chans, 'datatype', 'ersp', 'design', 1);
    assert(isequal(size(dErsp{2}), [8 20 32 4]));
    assert(relDiff(dErsp{2}, expErsp) < tol);

    [STUDY, dItc] = std_readdata(STUDY, ALLEEG, 'channels', chans, 'datatype', 'itc', 'design', 1);
    assert(isequal(size(dItc{2}), [8 20 32 4]));
    assert(relDiff(dItc{2}, expItc) < tol);
    for s = find(counts == 1)
      assert(max(abs(double(dItc{2}(:, :, :, s)) - 1), [], 'all') < tol);
    end

    % Second identical calls hit STUDY.cache and return the same data.
    cacheCount = numel(STUDY.cache);
    [STUDY, dErspCached] = std_readdata(STUDY, ALLEEG, 'channels', chans, 'datatype', 'ersp', 'design', 1);
    [STUDY, dItcCached] = std_readdata(STUDY, ALLEEG, 'channels', chans, 'datatype', 'itc', 'design', 1);
    assert(numel(STUDY.cache) == cacheCount);
    assert(isequal(dErspCached, dErsp) && isequal(dItcCached, dItc));

    [~, dSingleErsp] = std_readdata(STUDY, ALLEEG, 'channels', chans, 'datatype', 'ersp', 'design', 1, 'singletrials', 'on');
    [~, dSingleItc] = std_readdata(STUDY, ALLEEG, 'channels', chans, 'datatype', 'itc', 'design', 1, 'singletrials', 'on');
    assert(isequal(size(dSingleErsp{2}), [8 20 32 sum(counts)]));
    assert(isequal(size(dSingleItc{2}), [8 20 32 sum(counts)]));
    assert(relDiff(dSingleErsp{2}, expSingleErsp) < tol);

    if k == 1
      % Single-channel reads must remain unchanged.
      [~, czErsp] = std_readdata(STUDY, ALLEEG, 'channels', {'Cz'}, 'datatype', 'ersp', 'design', 1);
      [~, czItc] = std_readdata(STUDY, ALLEEG, 'channels', {'Cz'}, 'datatype', 'itc', 'design', 1);
      assert(isequal(size(czErsp{2}), [8 20 4]) && relDiff(czErsp{2}, squeeze(expErsp(:, :, czIdx, :))) < tol);
      assert(isequal(size(czItc{2}), [8 20 4]) && relDiff(czItc{2}, squeeze(expItc(:, :, czIdx, :))) < tol);
    end

    if isequal(counts, [1 3 3 3])
      for dtype = {'ersp', 'itc'}
        std_erspplot(STUDY, ALLEEG, 'channels', chans, 'datatype', dtype{1}, ...
          'topotime', [300 500], 'topofreq', [8 12], 'design', 1);
        assert(numel(findall(gcf, 'type', 'surface')) == 2);
        close all
      end

      STUDY = std_precomp(STUDY, ALLEEG, 'components', 'ersp', 'on', 'itc', 'on', ...
        'recompute', 'on', 'erspparams', tfParams);
      STUDY = std_createclust(STUDY, ALLEEG, ...
        'clusterind', mod(0:length(STUDY.cluster(1).comps) - 1, 2), 'algorithm', {'manual'});
      [sets, order] = sort(STUDY.cluster(2).sets(1, :));
      comps = STUDY.cluster(2).comps(order);
      expClustErsp = zeros(8, 20, numel(comps));
      expClustItc = zeros(8, 20, numel(comps));
      for m = 1:numel(comps)
        saved = load('-mat', fullfile(folder, [subjNames{sets(m)} '.icatimef']));
        idx = find(strcmp({saved.trialinfo.kind}, 'rare'));
        tf = double(saved.(sprintf('comp%d', comps(m)))(:, :, idx));
        expClustErsp(:, :, m) = mean(abs(tf).^2, 3);
        expClustItc(:, :, m) = abs(mean(tf ./ abs(tf), 3));
      end
      [STUDY, cErsp] = std_readdata(STUDY, ALLEEG, 'clusters', 2, 'datatype', 'ersp', 'design', 1);
      [STUDY, cItc] = std_readdata(STUDY, ALLEEG, 'clusters', 2, 'datatype', 'itc', 'design', 1);
      assert(isequal(size(cErsp{2}), size(expClustErsp)) && relDiff(cErsp{2}, expClustErsp) < tol);
      assert(isequal(size(cItc{2}), size(expClustItc)) && relDiff(cItc{2}, expClustItc) < tol);

      STUDY = std_precomp(STUDY, ALLEEG, {}, 'ersp', 'on', 'itc', 'off', ...
        'recompute', 'on', 'erspparams', [tfParams {'trialbase', 'full'}]);
      expFull = zeros(8, 20, 32, 4);
      for s = 1:4
        saved = load('-mat', fullfile(folder, [subjNames{s} '.dattimef']));
        idx = find(strcmp({saved.trialinfo.kind}, 'rare'));
        for c = 1:32
          pow = abs(double(saved.(sprintf('chan%d', c))(:, :, idx))).^2;
          expFull(:, :, c, s) = mean(pow ./ mean(pow, 2), 3);
        end
      end
      [~, dFull] = std_readdata(STUDY, ALLEEG, 'channels', chans, 'datatype', 'ersp', 'design', 1);
      assert(isequal(size(dFull{2}), [8 20 32 4]) && relDiff(dFull{2}, expFull) < tol);
      prevCounts = [0 0 0 0];
    else
      prevCounts = counts;
    end
  end
end
