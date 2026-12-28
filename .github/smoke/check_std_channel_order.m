% Changing only channel order across STUDY subjects leaves ERP, spectrum, ERP image, ERSP, and ITC unchanged.
if ~exist('OCTAVE_VERSION', 'builtin')
  rootFolder = tempname;
  mkdir(rootFolder);
  cleanup = onCleanup(@() rmdir(rootFolder, 's'));

  L = {'Fz', 'Cz', 'Pz', 'Oz', 'C3', 'C4'};
  t = (0:127) / 128 - 0.25;
  phi = reshape(2 * pi * (0:23) / 24, 1, 1, 24);
  bg = 0.35 * (cos(2 * pi * 8 * t + phi) + cos(2 * pi * 16 * t + 2 * phi) + cos(2 * pi * 24 * t + 3 * phi));
  X = bsxfun(@plus, repmat(sin(2 * pi * (6:4:26)' * t), 1, 1, 24), bg);

  cases = {
    'ref',     {1:6, 1:6}
    'mix',     {1:6, [2 3 1 6 5 4]}
    'noz_ref', {1:6, [1 2 3 5 6]}
    'noz_mix', {1:6, [2 3 1 6 5]}
  };
  studies = cell(size(cases, 1), 1);
  alleegs = cell(size(cases, 1), 1);
  folders = cell(size(cases, 1), 1);
  cedFile = which('Standard-10-20-Cap81.ced');

  for icase = 1:size(cases, 1)
    folder = fullfile(rootFolder, cases{icase, 1});
    mkdir(folder);
    folders{icase} = folder;
    permsCase = cases{icase, 2};
    cmd = cell(1, 2);
    for s = 1:2
      p = permsCase{s};
      id = sprintf('s%02d', s);
      E = pop_importdata('dataformat', 'array', 'data', X(p, :, :), ...
        'srate', 128, 'xmin', -0.25, 'nbchan', length(p), 'pnts', 128);
      E.chanlocs = struct('labels', L(p));
      E = pop_chanedit(E, 'lookup', cedFile);
      for r = 1:24
        E.event(r).type = 'stim';
        E.event(r).latency = (r - 1) * 128 + 33;
        E.event(r).epoch = r;
      end
      E = eeg_checkset(E, 'eventconsistency');
      E.subject = id;
      E.condition = 'stim';
      E.setname = id;
      pop_saveset(E, 'filename', [id '.set'], 'filepath', folder);
      cmd{s} = {'index', s, 'load', fullfile(folder, [id '.set']), 'subject', id, 'condition', 'stim'};
    end
    [S, A] = std_editset([], [], 'name', cases{icase, 1}, 'commands', cmd, ...
      'updatedat', 'off', 'filename', 'test.study', 'filepath', folder);
    S = std_makedesign(S, A, 1, 'name', 'all', 'variable1', '', 'variable2', '', 'subjselect', S.subject);
    S = pop_erpimparams(S, 'default');
    [S, A] = std_precomp(S, A, 'channels', 'interp', 'on', 'recompute', 'on', 'rmicacomps', 'off', ...
      'erp', 'on', 'spec', 'on', 'specparams', {'specmode', 'fft'}, ...
      'erpim', 'on', 'erpimparams', {'nlines', 6, 'smoothing', 3}, ...
      'ersp', 'on', 'itc', 'on', 'erspparams', {'cycles', [3 0.5], 'nfreqs', 12, 'timesout', 32});
    studies{icase} = S;
    alleegs{icase} = A;
  end

  erpFile = load('-mat', fullfile(folders{2}, 's02.daterp'));
  assert(length(erpFile.labels) == length(L));
  for k = 1:length(erpFile.labels)
    origIdx = find(strcmp(L, erpFile.labels{k}));
    assert(numel(origIdx) == 1);
    got = double(erpFile.(sprintf('chan%d', k)));
    ref = squeeze(X(origIdx, :, :));
    assert(isequal(size(got), size(ref)));
    assert(max(abs(got(:) - ref(:))) <= 1e-6 * max(abs(ref(:))));
  end

  [~, dFz] = std_readdata(studies{2}, alleegs{2}, 'channels', {'Fz'}, 'datatype', 'erp', 'design', 1);
  [~, bins] = max(abs(fft(reshape(double(dFz{1}), 128, 2))), [], 1);
  assert(isequal(bins - 1, [6 6]));

  measures = {'erp', 'spec', 'erpim', 'ersp', 'itc'};
  pairs = [1 2; 3 4];
  for ip = 1:size(pairs, 1)
    Sref = studies{pairs(ip, 1)};
    Aref = alleegs{pairs(ip, 1)};
    Smix = studies{pairs(ip, 2)};
    Amix = alleegs{pairs(ip, 2)};
    for im = 1:length(measures)
      for ic = 1:length(L)
        [Sref, dRef] = std_readdata(Sref, Aref, 'channels', L(ic), 'datatype', measures{im}, 'design', 1);
        [Smix, dMix] = std_readdata(Smix, Amix, 'channels', L(ic), 'datatype', measures{im}, 'design', 1);
        assert(~isempty(dRef) && ~isempty(dRef{1}) && ~isempty(dMix) && ~isempty(dMix{1}));
        assert(isequal(size(dMix{1}), size(dRef{1})));
        scale = max(abs(double(dRef{1}(:))));
        assert(scale > 0);
        err = max(abs(double(dMix{1}(:)) - double(dRef{1}(:))));
        assert(err <= 1e-6 * scale, 'Mismatch in pair %d for %s on %s: %g > %g', ...
          ip, measures{im}, L{ic}, err, 1e-6 * scale);
      end
    end
  end
end
