% After epoch rejection, trial labels must match a fresh STUDY of the same datasets.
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
    'latency', num2cell(lats), 'epoch', num2cell(1:Ebase.trials), 'num', num2cell(1:Ebase.trials));
  Ebase.urevent = [];
  Ebase.epoch = [];
  Ebase = eeg_checkset(Ebase, 'eventconsistency');
  Ebase = eeg_checkset(Ebase, 'makeur');
  czInd = find(strcmp({Ebase.chanlocs.labels}, 'Cz'));

  conds = {'c1', 'c2'};
  blocks = {1:20, 21:40};
  cmds = cell(1, 2);
  clear ALLEEG;
  for j = 1:2
    A = pop_select(Ebase, 'trial', blocks{j});
    A.subject = 's01';
    A.condition = conds{j};
    A.session = 1;
    ALLEEG(j) = pop_saveset(eeg_checkset(A), 'filename', ['s01_' conds{j} '.set'], 'filepath', outdir);
    cmds{j} = {'index', j, 'subject', 's01', 'condition', conds{j}, 'session', 1};
  end
  args = {'name', 'trialinfo_test', 'updatedat', 'off', 'commands', cmds, 'filepath', outdir};
  [STUDY, ALLEEG] = std_editset([], ALLEEG, args{:});
  [STUDY, ALLEEG] = std_checkset(STUDY, ALLEEG);
  STUDY = std_makedesign(STUDY, ALLEEG, 1, 'variable1', 'condition', 'values1', conds, ...
    'vartype1', 'categorical', 'pairing1', 'on', 'subjselect', STUDY.subject);
  msg = evalc('unchanged = std_checkset(STUDY, ALLEEG);');
  assert(isequaln(unchanged.datasetinfo, STUDY.datasetinfo));
  assert(~contains(msg, 'Rebuilding trial information'));

  % A missing label set with valid events must still be repaired.
  partial = STUDY;
  partial.datasetinfo(2).trialinfo = [];
  repaired = std_checkset(partial, ALLEEG);
  assert(isequaln(repaired.datasetinfo, STUDY.datasetinfo));

  original = ALLEEG(2);
  for scenario = 'ABCD'
    A = original;
    if scenario ~= 'D'
      A = pop_select(A, 'trial', 6:20);
    end
    if scenario == 'B' || scenario == 'D'
      A.event(end).latency = A.event(end).latency + 0.1 * A.srate;
      A = eeg_checkset(A, 'eventconsistency');
    elseif scenario == 'C'
      A.event = [];
      A.urevent = [];
      A.epoch = [];
    end
    ALLEEG(2) = pop_saveset(eeg_checkset(A), 'filename', 's01_c2.set', 'filepath', outdir);
    if scenario == 'D'
      edited = std_maketrialinfo(STUDY, ALLEEG);
    else
      edited = std_checkset(STUDY, ALLEEG);
    end
    fresh = std_editset([], ALLEEG, args{:});
    fresh = std_checkset(fresh, ALLEEG);
    hasInfo = isfield(edited.datasetinfo, 'trialinfo');
    assert(hasInfo == isfield(fresh.datasetinfo, 'trialinfo'));
    if hasInfo
      assert(isequaln({edited.datasetinfo.trialinfo}, {fresh.datasetinfo.trialinfo}), ...
        'Case %s: edited STUDY has %d c2 labels, fresh STUDY has %d', scenario, ...
        numel(edited.datasetinfo(2).trialinfo), numel(fresh.datasetinfo(2).trialinfo));
    end
    if scenario == 'C'
      assert(~hasInfo || all(cellfun(@isempty, {edited.datasetinfo.trialinfo})));
    else
      assert(numel(edited.datasetinfo(1).trialinfo) == 20);
      if scenario == 'A'
        assert(isequal([edited.datasetinfo(2).trialinfo.num], 26:40));
      else
        assert(isempty(edited.datasetinfo(2).trialinfo));
      end
      if scenario == 'D', continue; end
      msg = evalc('again = std_checkset(edited, ALLEEG);');
      assert(isequaln(again.datasetinfo, edited.datasetinfo));
      assert(~contains(msg, 'Rebuilding trial information'), 'Case %s: repeated rebuild', scenario);
    end

    extra = {};
    if scenario == 'A'
      erspParams = {'cycles', 0, 'nfreqs', 8, 'ntimesout', 10, 'freqs', [5 20], 'baseline', NaN, 'verbose', 'off'};
      extra = {'ersp', 'on', 'erspparams', erspParams};
    end
    [edited, data] = std_precomp(edited, ALLEEG, 'channels', 'recompute', 'on', ...
      'savetrials', 'on', 'interp', 'off', 'erp', 'on', extra{:});
    clear std_readfile;
    F = load('-mat', fullfile(outdir, 's01.daterp'));
    assert(numel(F.trialinfo) == 35);
    assert(all(strcmp({F.trialinfo(1:20).condition}, 'c1')));
    assert(all(strcmp({F.trialinfo(21:35).condition}, 'c2')));
    [~, erp] = std_readdata(edited, data, 'channels', {'Cz'}, 'design', 1, 'datatype', 'erp');
    refErp = double(mean(ALLEEG(2).data(czInd, :, :), 3))';
    assert(norm(double(erp{2}(:, 1)) - refErp) / norm(refErp) < 1e-6);
    if scenario == 'A'
      assert(isequal([F.trialinfo(21:35).num], 26:40));
      Ft = load('-mat', fullfile(outdir, 's01.dattimef'));
      assert(isequaln(Ft.trialinfo, F.trialinfo));
      z = double(Ft.(sprintf('chan%d', find(strcmp(Ft.labels, 'Cz')))));
      refErsp = mean(abs(z(:, :, 21:35)).^2, 3);
      [~, ersp] = std_readdata(edited, data, 'channels', {'Cz'}, 'design', 1, 'datatype', 'ersp');
      assert(norm(double(ersp{2}(:, :, 1)) - refErsp, 'fro') / norm(refErsp, 'fro') < 1e-6);
    end
  end
end
