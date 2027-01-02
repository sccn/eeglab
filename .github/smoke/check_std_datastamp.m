% Smoke checks for STUDY measure file stamping (std_datasum, std_datastamp, std_checkstamp).

% 1. Portable checksum test vectors and stamp format (runs in MATLAB and Octave)
assert(strcmp(std_datasum(uint8([])), '0-0-0'));
assert(strcmp(std_datasum(uint8('abc')), '3-63757658-22025192'));
assert(strcmp(std_datasum(single(0:4999) / 7), '20000-35913868-55900857'));

epMeasureFile = fullfile(EEGep.filepath, 'S01.daterp');
epStamp = std_datastamp(epMeasureFile, EEGep, {EEGep.chanlocs.labels}, ...
  struct('rmbase', [-200 0], 'savetrials', 'on'));
assert(ischar(epStamp) && size(epStamp, 1) == 1 && epStamp(end) == char(10));
assert(~isempty(strfind(epStamp, ['eeglab-datastamp=1' char(10)])));
assert(~isempty(strfind(epStamp, ['measure=daterp' char(10)])));
assert(~isempty(strfind(epStamp, ['set1.dims=32,384,80,128,-1' char(10)])));
assert(~isempty(strfind(epStamp, ['set1.ica=4224-11828229-12931907,4224-13625943-58637786' char(10)])));
assert(~isempty(strfind(epStamp, ['opt.rmbase=-200,0' char(10)])));

% Check NaN, minus zero, accents, structs, cells, matrices, and '?' non-matching
Eoct = EEGep;
Eoct.nbchan = 2;
Eoct.pnts = 8;
Eoct.trials = 2;
Eoct.data = single(reshape(1:32, [2, 8, 2]));
Eoct.data(1, 2, 1) = single(NaN);
Eoct.data(2, 3, 1) = -single(0);
Eoct.chanlocs = EEGep.chanlocs(1:2);
if exist('native2unicode', 'builtin') || exist('native2unicode', 'file')
  accentLabel = reshape(native2unicode(uint8([67 195 169]), 'UTF-8'), 1, []);
else
  accentLabel = char([67 195 169]);
end
Eoct.chanlocs(1).labels = accentLabel;
Eoct.icaweights = EEGep.icaweights(1:2, 1:2);
Eoct.icasphere = eye(2);
Eoct.icawinv = pinv(Eoct.icaweights);
Eoct.icachansind = [1 2];
Eoct.icaact = [];
Eoct.event = EEGep.event(1:2);
Eoct.filename = '';
Eoct.filepath = '';
Eoct.datfile = '';

tmpOctDir = tempname;
mkdir(tmpOctDir);
octCleanup = onCleanup(@() rmdir(tmpOctDir, 's'));
octErpFile = fullfile(tmpOctDir, 'oct.datspec');
octOpts = {'specmode', 'fft', 'ft_freqanalysis_opt', {'cfg', struct('b', [1 2; 3 4], 'a', accentLabel)}, 'win', 8};
octStamp = std_datastamp(octErpFile, Eoct, {Eoct.chanlocs.labels}, octOpts);
assert(~isempty(strfind(octStamp, 'rows=''C%C3%A9,')));
assert(~isempty(strfind(octStamp, 'opt.logtrials=''on')));
assert(~isempty(strfind(octStamp, 'opt.ft_freqanalysis_opt={''cfg;<a:''C%C3%A9;b:2x2:1,3,2,4>}')));
assert(~isempty(strfind(octStamp, 'opt.x.win=8')));

octStruct = struct('datastamp', octStamp);
save('-v6', octErpFile, '-struct', 'octStruct');
[okOct, msgOct] = std_checkstamp(octErpFile, Eoct, {Eoct.chanlocs(2).labels}, octOpts);
assert(okOct && isempty(msgOct));

% Unsupported option value ('?') never matches, even against itself
badOpts = {'specmode', 'psd', 'badfn', @sin};
badStamp = std_datastamp(octErpFile, Eoct, {Eoct.chanlocs.labels}, badOpts);
assert(~isempty(strfind(badStamp, 'opt.x.badfn=?')));
badStruct = struct('datastamp', badStamp);
save('-v6', octErpFile, '-struct', 'badStruct');
[okBad, msgBad] = std_checkstamp(octErpFile, Eoct, {Eoct.chanlocs.labels}, badOpts);
assert(~okBad && strcmp(msgBad, 'opt.x.badfn'));
clear octCleanup;

% 2. End-to-end STUDY precompute, reuse, invalidation, copy, and cleanup (MATLAB)
if ~exist('OCTAVE_VERSION', 'builtin')
  folder1 = tempname;
  mkdir(folder1);
  cleanup1 = onCleanup(@() rmdir(folder1, 's'));

  % Build 2 small subjects (4 channels, 18 trials, 4 ICA components) from EEGep
  Ebase = pop_select(EEGep, 'channel', 1:4, 'trial', 1:18);
  Ebase.icasphere = eye(4);
  Ebase.icaweights = EEGep.icaweights(1:4, 1:4);
  Ebase.icawinv = pinv(Ebase.icaweights * Ebase.icasphere);
  Ebase.icachansind = 1:4;
  Ebase.icaact = [];
  Ebase.reject.gcompreject = zeros(1, 4);
  Ebase = eeg_checkset(Ebase);

  E1 = Ebase;
  E2 = Ebase;
  E2.data = Ebase.data * 1.25 + 0.5;
  E2.icaact = [];
  E2 = eeg_checkset(E2);

  ALLEEG = pop_saveset(E1, 'filename', 'S01.set', 'filepath', folder1, 'savemode', 'twofiles');
  ALLEEG(2) = pop_saveset(E2, 'filename', 'S02.set', 'filepath', folder1, 'savemode', 'twofiles');
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'datastamp_study', 'updatedat', 'off', ...
    'commands', {{'index', 1, 'subject', 'S01', 'comps', 1:4}, {'index', 2, 'subject', 'S02', 'comps', 1:4}});
  [STUDY, ALLEEG] = std_checkset(STUDY, ALLEEG);
  STUDY.filepath = folder1;
  chanLabels = {ALLEEG(1).chanlocs.labels};
  allExts = {'.daterp', '.datspec', '.dattimef', '.daterpim', ...
             '.icaerp', '.icaspec', '.icatimef', '.icaerpim', '.icatopo'};
  dtypes = {'erp', 'spec', 'ersp', 'itc', 'erpim'};

  % Initial precompute for all channel and component measures
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'on', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'on', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', 'scalp', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});

  allFiles = {};
  for sIdx = 1:2
    sname = sprintf('S0%d', sIdx);
    for eIdx = 1:numel(allExts)
      f = fullfile(folder1, [sname allExts{eIdx}]);
      assert(exist(f, 'file') == 2);
      allFiles{end+1} = f;
    end
  end
  bytes1 = cell(1, numel(allFiles));
  for i = 1:numel(allFiles)
    fid = fopen(allFiles{i}, 'r'); bytes1{i} = fread(fid, Inf, '*uint8'); fclose(fid);
  end

  STUDY.cache = [];
  vals1 = struct();
  for i = 1:numel(dtypes)
    [~, vals1.(['c_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', dtypes{i});
    [~, vals1.(['k_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', dtypes{i});
  end
  vals1.topo1 = std_readtopo(ALLEEG, 1, 1:4);
  vals1.topo2 = std_readtopo(ALLEEG, 2, 1:4);

  % Second std_precomp with recompute off: file bytes unchanged and values equal
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'off', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', 'scalp', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  bytes2 = cell(1, numel(allFiles));
  for i = 1:numel(allFiles)
    fid = fopen(allFiles{i}, 'r'); bytes2{i} = fread(fid, Inf, '*uint8'); fclose(fid);
  end
  STUDY.cache = [];
  vals2 = struct();
  for i = 1:numel(dtypes)
    [~, vals2.(['c_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', dtypes{i});
    [~, vals2.(['k_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', dtypes{i});
  end
  % The same request again, all subjects from the cache: same values and axes
  for i = 1:numel(dtypes)
    for what = { { 'channels', chanLabels } { 'clusters', 1 } }
      [STUDYcache, first, x1, y1] = std_readdata(STUDY, ALLEEG, what{1}{:}, 'datatype', dtypes{i});
      [~, again, x2, y2] = std_readdata(STUDYcache, ALLEEG, what{1}{:}, 'datatype', dtypes{i});
      assert(isequaln(first, again) && isequaln(x1, x2) && isequaln(y1, y2));
    end
  end
  vals2.topo1 = std_readtopo(ALLEEG, 1, 1:4);
  vals2.topo2 = std_readtopo(ALLEEG, 2, 1:4);
  assert(isequal(bytes1, bytes2));
  assert(isequaln(vals1, vals2));

  % Requesting a single channel subset does not recompute a full-channel file
  s01ErpPath = fullfile(folder1, 'S01.daterp');
  fid = fopen(s01ErpPath, 'r'); s01ErpBefore = fread(fid, Inf, '*uint8'); fclose(fid);
  [subErp, ~] = std_erp(ALLEEG(1), 'channels', chanLabels(2), 'fileout', fullfile(folder1, 'S01'), ...
    'savetrials', 'on', 'recompute', 'off');
  assert(~isempty(subErp));
  fid = fopen(s01ErpPath, 'r'); s01ErpAfter = fread(fid, Inf, '*uint8'); fclose(fid);
  assert(isequal(s01ErpBefore, s01ErpAfter));

  % Unsaved in-memory edit (data * 2): std_readdata stops
  ALLEEGmem = ALLEEG;
  ALLEEGmem(1).data = ALLEEGmem(1).data * 2;
  ALLEEGmem(1).saved = 'no';
  for i = 1:numel(dtypes)
    threwC = false;
    try, std_readdata(STUDY, ALLEEGmem, 'channels', chanLabels, 'datatype', dtypes{i});
    catch ME, threwC = ~isempty(strfind(ME.message, 'run std_precomp again')); end
    assert(threwC);
    threwK = false;
    try, std_readdata(STUDY, ALLEEGmem, 'clusters', 1, 'datatype', dtypes{i});
    catch ME, threwK = ~isempty(strfind(ME.message, 'run std_precomp again')); end
    assert(threwK);
  end

  % Data times 2 saved under the same name: std_readdata stops, topographies stay valid
  s01TopoPath = fullfile(folder1, 'S01.icatopo');
  fid = fopen(s01TopoPath, 'r'); topoBytesBefore = fread(fid, Inf, '*uint8'); fclose(fid);
  ALLEEG(1).data = ALLEEG(1).data * 2;
  ALLEEG(1).icaact = [];
  ALLEEG(1) = pop_saveset(ALLEEG(1), 'filename', 'S01.set', 'filepath', folder1, 'savemode', 'twofiles');
  for i = 1:numel(dtypes)
    threwC = false;
    try, std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', dtypes{i});
    catch ME, threwC = ~isempty(strfind(ME.message, 'run std_precomp again')); end
    assert(threwC);
    threwK = false;
    try, std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', dtypes{i});
    catch ME, threwK = ~isempty(strfind(ME.message, 'run std_precomp again')); end
    assert(threwK);
  end

  topoGridStillValid = std_readtopo(ALLEEG, 1, 1:4);
  assert(isequaln(topoGridStillValid, vals1.topo1));
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'off', 'scalp', 'on');
  fid = fopen(s01TopoPath, 'r'); topoBytesAfter = fread(fid, Inf, '*uint8'); fclose(fid);
  assert(isequal(topoBytesBefore, topoBytesAfter));

  % std_precomp with recompute off recomputes and equals recompute on
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'off', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', 'scalp', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  STUDY.cache = [];
  valsRecompOff = struct();
  for i = 1:numel(dtypes)
    [~, valsRecompOff.(['c_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', dtypes{i});
    [~, valsRecompOff.(['k_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', dtypes{i});
  end

  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'on', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'on', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', 'scalp', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  STUDY.cache = [];
  valsRecompOn = struct();
  for i = 1:numel(dtypes)
    [~, valsRecompOn.(['c_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', dtypes{i});
    [~, valsRecompOn.(['k_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', dtypes{i});
  end
  assert(isequaln(valsRecompOff, valsRecompOn));

  % Change ICA weights: std_readtopo stops, std_precomp recomputes icatopo
  ALLEEG(1).icaweights = ALLEEG(1).icaweights([2 1 3 4], :);
  ALLEEG(1).icawinv = pinv(ALLEEG(1).icaweights * ALLEEG(1).icasphere);
  ALLEEG(1).icaact = [];
  ALLEEG(1) = pop_saveset(ALLEEG(1), 'filename', 'S01.set', 'filepath', folder1, 'savemode', 'twofiles');
  threwTopo = false;
  try, std_readtopo(ALLEEG, 1, 1:4);
  catch ME, threwTopo = ~isempty(strfind(ME.message, 'run std_precomp again')); end
  assert(threwTopo);
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'off', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', 'scalp', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  topoOff = std_readtopo(ALLEEG, 1, 1:4);
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'on', 'scalp', 'on');
  topoOn = std_readtopo(ALLEEG, 1, 1:4);
  assert(isequaln(topoOff, topoOn));

  % Edit one channel over a few points, saved with the same size
  ALLEEG(1).data(1, 2:4, 1) = ALLEEG(1).data(1, 2:4, 1) + 50;
  ALLEEG(1).icaact = [];
  ALLEEG(1) = pop_saveset(ALLEEG(1), 'filename', 'S01.set', 'filepath', folder1, 'savemode', 'twofiles');
  ALLEEGinfo = pop_loadset('filename', {'S01.set', 'S02.set'}, 'filepath', folder1, 'loadmode', 'info');
  threwSmallEdit = false;
  try, std_readdata(STUDY, ALLEEGinfo, 'channels', chanLabels, 'datatype', 'erp');
  catch ME, threwSmallEdit = ~isempty(strfind(ME.message, 'run std_precomp again')); end
  assert(threwSmallEdit);
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'off', ...
    'erp', 'on', 'spec', 'on', 'ersp', 'on', 'itc', 'on', 'erpim', 'on', 'scalp', 'on', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12});

  % Full 32x384x80 EEGep has stride s = 5, so points 2:4 miss sample and test full data check
  bigDir = tempname;
  mkdir(bigDir);
  bigCleanup = onCleanup(@() rmdir(bigDir, 's'));
  Ebig = pop_saveset(EEGep, 'filename', 'B01.set', 'filepath', bigDir, 'savemode', 'twofiles');
  bigErp = fullfile(bigDir, 'B01.daterp');
  std_erp(Ebig, 'channels', {Ebig.chanlocs.labels}, 'fileout', fullfile(bigDir, 'B01'), 'recompute', 'on');
  Ebig.data(1, 2:4, 1) = Ebig.data(1, 2:4, 1) + 25;
  Ebig = pop_saveset(Ebig, 'filename', 'B01.set', 'filepath', bigDir, 'savemode', 'twofiles');
  [okBig, msgBig] = std_checkstamp(bigErp, Ebig, {Ebig.chanlocs.labels}, struct());
  assert(~okBig && strcmp(msgBig, 'set1.data'));
  clear bigCleanup;

  % One changed option per measure: only that measure is recomputed
  chanFiles = {fullfile(folder1, 'S01.daterp'), fullfile(folder1, 'S01.datspec'), ...
               fullfile(folder1, 'S01.dattimef'), fullfile(folder1, 'S01.daterpim')};
  bSnap = cell(1, 4);
  for i = 1:4, fid = fopen(chanFiles{i}, 'r'); bSnap{i} = fread(fid, Inf, '*uint8'); fclose(fid); end

  erpOpts = {'rmbase', [-100 0]};
  specOpts = {};
  erspOpts = {'cycles', [3 0.5], 'nfreqs', 6, 'ntimesout', 12};
  erpimOpts = {};

  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts);
  bNext = cell(1, 4);
  for i = 1:4, fid = fopen(chanFiles{i}, 'r'); bNext{i} = fread(fid, Inf, '*uint8'); fclose(fid); end
  assert(~isequal(bSnap{1}, bNext{1}) && isequal(bSnap(2:4), bNext(2:4)));
  bSnap = bNext;

  specOpts = {'specmode', 'fft'};
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts);
  for i = 1:4, fid = fopen(chanFiles{i}, 'r'); bNext{i} = fread(fid, Inf, '*uint8'); fclose(fid); end
  assert(~isequal(bSnap{2}, bNext{2}) && isequal(bSnap([1 3 4]), bNext([1 3 4])));
  bSnap = bNext;

  erspOpts = {'cycles', [3 0.8], 'nfreqs', 6, 'ntimesout', 12};
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts);
  for i = 1:4, fid = fopen(chanFiles{i}, 'r'); bNext{i} = fread(fid, Inf, '*uint8'); fclose(fid); end
  assert(~isequal(bSnap{3}, bNext{3}) && isequal(bSnap([1 2 4]), bNext([1 2 4])));
  bSnap = bNext;

  erpimOpts = {'smoothing', 5};
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts);
  for i = 1:4, fid = fopen(chanFiles{i}, 'r'); bNext{i} = fread(fid, Inf, '*uint8'); fclose(fid); end
  assert(~isequal(bSnap{4}, bNext{4}) && isequal(bSnap(1:3), bNext(1:3)));

  % Sync component measures too before copying STUDY
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts, 'scalp', 'on');
  STUDY.cache = [];
  valsBeforeCopy = struct();
  for i = 1:numel(dtypes)
    [~, valsBeforeCopy.(['c_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', dtypes{i});
    [~, valsBeforeCopy.(['k_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', dtypes{i});
  end
  valsBeforeCopy.topo1 = std_readtopo(ALLEEG, 1, 1:4);
  valsBeforeCopy.topo2 = std_readtopo(ALLEEG, 2, 1:4);
  [~, erpim1ChanBefore] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels(1), 'datatype', 'erpim');

  % STUDY copied to another folder, new dates, original folder deleted: every file reused, ERP image included
  folder2 = tempname;
  mkdir(folder2);
  cleanup2 = onCleanup(@() rmdir(folder2, 's'));
  copyfile(fullfile(folder1, '*'), folder2);
  pause(1.1);
  listing2 = dir(folder2);
  for i = 1:numel(listing2)
    if ~listing2(i).isdir
      p = fullfile(folder2, listing2(i).name);
      fid = fopen(p, 'r'); bTmp = fread(fid, Inf, '*uint8'); fclose(fid);
      fid = fopen(p, 'w'); fwrite(fid, bTmp, 'uint8'); fclose(fid);
    end
  end
  clear cleanup1;
  for k = 1:numel(ALLEEG)
    ALLEEG(k).filepath = folder2;
    STUDY.datasetinfo(k).filepath = folder2;
  end
  STUDY.filepath = folder2;
  STUDY.cache = [];

  copiedFiles = {};
  for sIdx = 1:2
    sname = sprintf('S0%d', sIdx);
    for eIdx = 1:numel(allExts)
      copiedFiles{end+1} = fullfile(folder2, [sname allExts{eIdx}]);
    end
  end
  copiedBytesBefore = cell(1, numel(copiedFiles));
  for i = 1:numel(copiedFiles)
    fid = fopen(copiedFiles{i}, 'r'); copiedBytesBefore{i} = fread(fid, Inf, '*uint8'); fclose(fid);
  end

  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts);
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'allcomps', 'on', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts, 'scalp', 'on');

  copiedBytesAfter = cell(1, numel(copiedFiles));
  for i = 1:numel(copiedFiles)
    fid = fopen(copiedFiles{i}, 'r'); copiedBytesAfter{i} = fread(fid, Inf, '*uint8'); fclose(fid);
  end
  assert(isequal(copiedBytesBefore, copiedBytesAfter));

  STUDY.cache = [];
  valsAfterCopy = struct();
  for i = 1:numel(dtypes)
    [~, valsAfterCopy.(['c_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', dtypes{i});
    [~, valsAfterCopy.(['k_' dtypes{i}])] = std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', dtypes{i});
  end
  valsAfterCopy.topo1 = std_readtopo(ALLEEG, 1, 1:4);
  valsAfterCopy.topo2 = std_readtopo(ALLEEG, 2, 1:4);
  [~, erpim1ChanAfter] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels(1), 'datatype', 'erpim');
  assert(isequaln(valsBeforeCopy, valsAfterCopy));
  assert(isequaln(erpim1ChanBefore, erpim1ChanAfter));

  % .set saved again with a longer history: reused
  ALLEEG(1) = eegh('EEG = eeg_checkset(EEG); % extra history line for datastamp test', ALLEEG(1));
  ALLEEG(1).saved = 'no';
  ALLEEG(1) = pop_saveset(ALLEEG(1), 'filename', 'S01.set', 'filepath', folder2, 'savemode', 'twofiles');
  histBytesBefore = cell(1, numel(copiedFiles));
  for i = 1:numel(copiedFiles)
    fid = fopen(copiedFiles{i}, 'r'); histBytesBefore{i} = fread(fid, Inf, '*uint8'); fclose(fid);
  end
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts);
  histBytesAfter = cell(1, numel(copiedFiles));
  for i = 1:numel(copiedFiles)
    fid = fopen(copiedFiles{i}, 'r'); histBytesAfter{i} = fread(fid, Inf, '*uint8'); fclose(fid);
  end
  assert(isequal(histBytesBefore, histBytesAfter));

  % Changed event types: recomputed
  for e = 1:numel(ALLEEG(1).event)
    ALLEEG(1).event(e).type = 'changed_type';
  end
  ALLEEG(1).saved = 'no';
  ALLEEG(1) = pop_saveset(ALLEEG(1), 'filename', 'S01.set', 'filepath', folder2, 'savemode', 'twofiles');
  threwEvt = false;
  try, std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', 'erp');
  catch ME, threwEvt = ~isempty(strfind(ME.message, 'set1.events')); end
  assert(threwEvt);
  s01Erp2 = fullfile(folder2, 'S01.daterp');
  fid = fopen(s01Erp2, 'r'); erpBeforeEvt = fread(fid, Inf, '*uint8'); fclose(fid);
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts, 'spec', 'on', 'specparams', specOpts, ...
    'ersp', 'on', 'erspparams', erspOpts, 'erpim', 'on', 'erpimparams', erpimOpts);
  fid = fopen(s01Erp2, 'r'); erpAfterEvt = fread(fid, Inf, '*uint8'); fclose(fid);
  assert(~isequal(erpBeforeEvt, erpAfterEvt));

  % Stamp removed from a file: reused. Version changed to 999: recomputed without error
  S = load('-mat', s01Erp2);
  savedStamp = S.datastamp;
  Snostamp = rmfield(S, 'datastamp');
  std_savedat(s01Erp2, Snostamp);
  fid = fopen(s01Erp2, 'r'); noStampBytes = fread(fid, Inf, '*uint8'); fclose(fid);
  [~, erpLegacyRead] = std_readdata(STUDY, ALLEEG, 'channels', chanLabels, 'datatype', 'erp');
  assert(~isempty(erpLegacyRead));
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts);
  fid = fopen(s01Erp2, 'r'); noStampBytesAfter = fread(fid, Inf, '*uint8'); fclose(fid);
  assert(isequal(noStampBytes, noStampBytesAfter));

  Sv999 = S;
  Sv999.datastamp = strrep(savedStamp, 'eeglab-datastamp=1', 'eeglab-datastamp=999');
  std_savedat(s01Erp2, Sv999);
  [ok999, msg999] = std_checkstamp(s01Erp2, ALLEEG(1), chanLabels, erpOpts);
  assert(~ok999 && strcmp(msg999, 'eeglab-datastamp'));
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts);
  Srecomp = load('-mat', s01Erp2, 'datastamp');
  assert(~isempty(strfind(Srecomp.datastamp, ['eeglab-datastamp=1' char(10)])));

  % Edit after computing only the ERP again: the stale spectrum file is gone
  assert(exist(fullfile(folder2, 'S01.datspec'), 'file') == 2);
  assert(exist(fullfile(folder2, 'S02.datspec'), 'file') == 2);
  ALLEEG(1).data = ALLEEG(1).data * 1.5;
  ALLEEG(1).icaact = [];
  ALLEEG(1) = pop_saveset(ALLEEG(1), 'filename', 'S01.set', 'filepath', folder2, 'savemode', 'twofiles');
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'channels', 'recompute', 'off', ...
    'erp', 'on', 'erpparams', erpOpts);
  assert(exist(fullfile(folder2, 'S01.daterp'), 'file') == 2);
  assert(exist(fullfile(folder2, 'S01.datspec'), 'file') == 0);
  assert(exist(fullfile(folder2, 'S02.datspec'), 'file') == 2);

  clear cleanup2;
end
