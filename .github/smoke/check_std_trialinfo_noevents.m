% STUDY measure files must store one trialinfo entry per epoch with or without events.
if ~exist('OCTAVE_VERSION', 'builtin')
  outdir = tempname;
  mkdir(outdir);
  cleanup = onCleanup(@() rmdir(outdir, 's'));

  Ebase = pop_select(EEGep, 'channel', {'Fz', 'Cz', 'Pz'});
  Ebase.icaweights  = [];
  Ebase.icasphere   = [];
  Ebase.icawinv     = [];
  Ebase.icaact      = [];
  Ebase.icachansind = [];
  lats = eeg_lat2point(zeros(1, Ebase.trials), 1:Ebase.trials, Ebase.srate, [Ebase.xmin Ebase.xmax]);
  Ebase.event = struct('type', repmat({'tle'}, 1, Ebase.trials), ...
    'latency', num2cell(lats), 'epoch', num2cell(1:Ebase.trials));
  Ebase.urevent = [];
  Ebase.epoch = [];
  Ebase = eeg_checkset(Ebase, 'eventconsistency');
  Ebase = eeg_checkset(Ebase, 'makeur');
  czInd = find(strcmp({Ebase.chanlocs.labels}, 'Cz'));

  Ec1 = pop_select(Ebase, 'trial', 1:17);
  Ec2 = pop_select(Ebase, 'trial', 18:37);
  erspParams = {'cycles', 0, 'nfreqs', 8, 'ntimesout', 10, 'freqs', [5 20], 'baseline', NaN, 'verbose', 'off'};
  erpimParams = {'nlines', 5, 'smoothing', 5};

  % Single-dataset reference for c2 transforms.
  refdir = fullfile(outdir, 'c2only');
  mkdir(refdir);
  Aref = Ec2;
  Aref.subject = 's01';
  Aref.condition = 'c2';
  Aref.session = 1;
  Aref = pop_saveset(eeg_checkset(Aref), 'filename', 's01_c2.set', 'filepath', refdir);
  [Sref, Dref] = std_editset([], Aref, 'name', 'c2ref', 'updatedat', 'off', ...
    'commands', {{'index', 1, 'subject', 's01', 'condition', 'c2', 'session', 1}}, 'filepath', refdir);
  [Sref, Dref] = std_checkset(Sref, Dref);
  [Sref, Dref] = std_precomp(Sref, Dref, 'channels', 'recompute', 'on', 'savetrials', 'on', ...
    'interp', 'off', 'ersp', 'on', 'itc', 'on', 'erspparams', erspParams);
  Fref = load('-mat', fullfile(refdir, 's01.dattimef'));
  zRefC2 = double(Fref.(sprintf('chan%d', find(strcmp(Fref.labels, 'Cz')))));
  assert(size(zRefC2, 3) == 20);

  patterns = {
    'full', 'full'
    'none', 'none'
    'none', 'full'
    'full', 'none'
    'late', 'late'
    'full', 'late'
    'late', 'full'
  };
  blocks = {1:17, 18:37};
  srcSets = {Ec1, Ec2};
  conds = {'c1', 'c2'};

  for p = 1:size(patterns, 1)
    patdir = fullfile(outdir, sprintf('pat%d', p));
    mkdir(patdir);
    clear ALLEEG;
    cmds = cell(1, 2);
    for j = 1:2
      A = srcSets{j};
      if strcmp(patterns{p, j}, 'none')
        A.event = [];
        A.urevent = [];
        A.epoch = [];
        A = eeg_checkset(A);
      elseif strcmp(patterns{p, j}, 'late')
        A.event(end).latency = A.event(end).latency + 0.1 * A.srate;
        A = eeg_checkset(A, 'eventconsistency');
      end
      A.subject = 's01';
      A.condition = conds{j};
      A.session = 1;
      fn = sprintf('s01_%s.set', conds{j});
      ALLEEG(j) = pop_saveset(A, 'filename', fn, 'filepath', patdir);
      cmds{j} = {'index', j, 'subject', 's01', 'condition', conds{j}, 'session', 1};
    end

    [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'trialinfo_test', 'updatedat', 'off', ...
      'commands', cmds, 'filepath', patdir);
    [STUDY, ALLEEG] = std_checkset(STUDY, ALLEEG);
    STUDY = std_makedesign(STUDY, ALLEEG, 1, 'variable1', 'condition', 'values1', conds, ...
      'vartype1', 'categorical', 'pairing1', 'on', 'subjselect', STUDY.subject);
    [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', ...
      'recompute', 'on', 'savetrials', 'on', 'interp', 'off', ...
      'erp', 'on', 'spec', 'on', 'specparams', {'specmode', 'fft'}, ...
      'ersp', 'on', 'itc', 'on', 'erspparams', erspParams, ...
      'erpim', 'on', 'erpimparams', erpimParams);

    exts = {'.daterp', '.datspec', '.dattimef', '.daterpim'};
    for e = 1:numel(exts)
      F = load('-mat', fullfile(patdir, ['s01' exts{e}]));
      assert(numel(F.trialinfo) == 37, 'Pattern %d %s has %d labels', p, exts{e}, numel(F.trialinfo));
      assert(all(strcmp({F.trialinfo(1:17).condition}, 'c1')));
      assert(all(strcmp({F.trialinfo(18:37).condition}, 'c2')));
    end

    Ft = load('-mat', fullfile(patdir, 's01.dattimef'));
    z = double(Ft.(sprintf('chan%d', find(strcmp(Ft.labels, 'Cz')))));
    assert(size(z, 3) == 37);
    assert(norm(z(:,:,18:37) - zRefC2, 'fro') / norm(zRefC2, 'fro') < 1e-6);

    [~, ersp] = std_readdata(STUDY, ALLEEG, 'channels', {'Cz'}, 'design', 1, 'datatype', 'ersp');
    [~, itc]  = std_readdata(STUDY, ALLEEG, 'channels', {'Cz'}, 'design', 1, 'datatype', 'itc');
    [~, erp]  = std_readdata(STUDY, ALLEEG, 'channels', {'Cz'}, 'design', 1, 'datatype', 'erp');

    for j = 1:2
      zb = z(:, :, blocks{j});
      refErsp = mean(abs(zb).^2, 3);
      refItc  = abs(mean(zb ./ abs(zb), 3));
      refErp  = double(mean(ALLEEG(j).data(czInd, :, :), 3))';
      gotErsp = double(ersp{j}(:, :, 1));
      gotItc  = double(itc{j}(:, :, 1));
      gotErp  = double(erp{j}(:, 1));
      assert(norm(gotErsp - refErsp, 'fro') / norm(refErsp, 'fro') < 1e-6);
      assert(max(abs(gotItc(:) - refItc(:))) < 1e-6);
      assert(norm(gotErp - refErp) / norm(refErp) < 1e-6);
    end

    erpimTrials = std_readfile(fullfile(patdir, 's01.daterpim'), 'channels', {'Cz'}, ...
      'designvar', struct(STUDY.design(1).variable));
    for j = 1:2
      refTrials = double(squeeze(ALLEEG(j).data(czInd, :, :)));
      assert(isequal(size(erpimTrials{j}), size(refTrials)));
      assert(norm(double(erpimTrials{j}) - refTrials, 'fro') / norm(refTrials, 'fro') < 1e-6);
    end
  end

  % Short trialinfo in saved .dattimef and .daterpim must raise the recompute error.
  for ext = {'.dattimef', '.daterpim'}
    fpath = fullfile(patdir, ['s01' ext{1}]);
    Sfile = load('-mat', fpath);
    Sfile.trialinfo = Sfile.trialinfo(1:2);
    std_savedat(fpath, Sfile);
  end

  badCalls = {
    @() std_readfile(fullfile(patdir, 's01.dattimef'), 'channels', {'Cz'}, 'designvar', struct(STUDY.design(1).variable))
    @() std_readfile(fullfile(patdir, 's01.daterpim'), 'channels', {'Cz'}, 'designvar', struct(STUDY.design(1).variable))
    @() std_readfile(fullfile(patdir, 's01.daterpim'), 'channels', {'Fz', 'Cz', 'Pz'}, 'designvar', struct(STUDY.design(1).variable))
  };
  for b = 1:numel(badCalls)
    didErr = false;
    try
      badCalls{b}();
    catch ME
      didErr = ~isempty(strfind(ME.message, 'Overwrite files on disk'));
      if ~didErr
        rethrow(ME);
      end
    end
    assert(didErr, 'Expected short trialinfo error in case %d', b);
  end

  % Rejecting epochs and recomputing ERP image must refresh cached trials on same-channel re-read.
  rejdir = fullfile(outdir, 'rej');
  mkdir(rejdir);
  clear Drej;
  rejRanges = {1:20, 21:40};
  cmdsRej = cell(1, 2);
  for j = 1:2
    A = pop_select(Ebase, 'trial', rejRanges{j});
    A.event = [];
    A.urevent = [];
    A.epoch = [];
    A.subject = 's01';
    A.condition = conds{j};
    A.session = 1;
    A = eeg_checkset(A);
    fn = sprintf('s01_%s.set', conds{j});
    Drej(j) = pop_saveset(A, 'filename', fn, 'filepath', rejdir);
    cmdsRej{j} = {'index', j, 'subject', 's01', 'condition', conds{j}, 'session', 1};
  end
  [Srej, Drej] = std_editset([], Drej, 'name', 'rejtest', 'updatedat', 'off', ...
    'commands', cmdsRej, 'filepath', rejdir);
  [Srej, Drej] = std_checkset(Srej, Drej);
  Srej = std_makedesign(Srej, Drej, 1, 'variable1', 'condition', 'values1', conds, ...
    'vartype1', 'categorical', 'pairing1', 'on', 'subjselect', Srej.subject);
  [Srej, Drej] = std_precomp(Srej, Drej, 'channels', ...
    'recompute', 'on', 'savetrials', 'on', 'interp', 'off', ...
    'erpim', 'on', 'erpimparams', erpimParams);

  erpimBefore = std_readfile(fullfile(rejdir, 's01.daterpim'), 'channels', {'Cz'}, ...
    'designvar', struct(Srej.design(1).variable));
  assert(size(erpimBefore{1}, 2) == 20 && size(erpimBefore{2}, 2) == 20);

  Drej(2) = pop_select(Drej(2), 'trial', 6:20);
  Drej(2) = pop_saveset(eeg_checkset(Drej(2)), 'filename', 's01_c2.set', 'filepath', rejdir);
  [Srej, Drej] = std_checkset(Srej, Drej);
  [Srej, Drej] = std_precomp(Srej, Drej, 'channels', ...
    'recompute', 'on', 'savetrials', 'on', 'interp', 'off', ...
    'erpim', 'on', 'erpimparams', erpimParams);

  erpimAfter = std_readfile(fullfile(rejdir, 's01.daterpim'), 'channels', {'Cz'}, ...
    'designvar', struct(Srej.design(1).variable));
  refC1After = double(squeeze(Drej(1).data(czInd, :, :)));
  refC2After = double(squeeze(Drej(2).data(czInd, :, :)));
  assert(isequal(size(erpimAfter{1}), [Drej(1).pnts 20]));
  assert(isequal(size(erpimAfter{2}), [Drej(2).pnts 15]));
  assert(norm(double(erpimAfter{1}) - refC1After, 'fro') / norm(refC1After, 'fro') < 1e-6);
  assert(norm(double(erpimAfter{2}) - refC2After, 'fro') / norm(refC2After, 'fro') < 1e-6);

  % Component measures without events.
  icadir = fullfile(outdir, 'ica');
  mkdir(icadir);
  clear Dica;
  icaRanges = {1:20, 21:40};
  cmdsIca = cell(1, 2);
  for j = 1:2
    A = pop_select(EEGep, 'trial', icaRanges{j});
    A.event = [];
    A.urevent = [];
    A.epoch = [];
    A.icaact = [];
    A.subject = 's01';
    A.condition = conds{j};
    A.session = 1;
    A = eeg_checkset(A);
    fn = sprintf('s01_%s.set', conds{j});
    Dica(j) = pop_saveset(A, 'filename', fn, 'filepath', icadir);
    cmdsIca{j} = {'index', j, 'subject', 's01', 'condition', conds{j}, 'session', 1, 'comps', 1:2};
  end
  [Sica, Dica] = std_editset([], Dica, 'name', 'icatest', 'updatedat', 'off', ...
    'commands', cmdsIca, 'filepath', icadir);
  [Sica, Dica] = std_checkset(Sica, Dica);
  Sica = std_makedesign(Sica, Dica, 1, 'variable1', 'condition', 'values1', conds, ...
    'vartype1', 'categorical', 'pairing1', 'on', 'subjselect', Sica.subject);
  [Sica, Dica] = std_precomp(Sica, Dica, 'components', ...
    'recompute', 'on', 'savetrials', 'on', ...
    'ersp', 'on', 'itc', 'on', 'erspparams', erspParams, ...
    'erpim', 'on', 'erpimparams', erpimParams);

  FicaTf = load('-mat', fullfile(icadir, 's01.icatimef'));
  FicaEi = load('-mat', fullfile(icadir, 's01.icaerpim'));
  assert(numel(FicaTf.trialinfo) == 40);
  assert(numel(FicaEi.trialinfo) == 40);
  assert(all(strcmp({FicaTf.trialinfo(1:20).condition}, 'c1')));
  assert(all(strcmp({FicaTf.trialinfo(21:40).condition}, 'c2')));
  assert(all(strcmp({FicaEi.trialinfo(1:20).condition}, 'c1')));
  assert(all(strcmp({FicaEi.trialinfo(21:40).condition}, 'c2')));

  tfRead = std_readfile(fullfile(icadir, 's01.icatimef'), 'components', 1:2, ...
    'designvar', struct(Sica.design(1).variable));
  eiRead = std_readfile(fullfile(icadir, 's01.icaerpim'), 'components', 1:2, ...
    'designvar', struct(Sica.design(1).variable));
  actC2 = double(eeg_getdatact(Dica(2), 'component', 1:2));
  for c = 1:2
    refTf = double(FicaTf.(sprintf('comp%d', c))(:, :, 21:40));
    gotTf = double(tfRead{2}(:, :, :, c));
    assert(norm(gotTf(:) - refTf(:)) / norm(refTf(:)) < 1e-6);

    refEi = squeeze(actC2(c, :, :));
    gotEi = double(eiRead{2}(:, :, c));
    assert(norm(gotEi - refEi, 'fro') / norm(refEi, 'fro') < 1e-6);
  end
end
