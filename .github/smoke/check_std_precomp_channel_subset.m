% Precomputing a channel subset must match precomputing all channels for ERP, ERP image, and ERSP.
if ~exist('EEGep', 'var') || isempty(EEGep)
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end

chanNames = {'Fz', 'Cz', 'Pz', 'Oz', 'C3', 'C4'};
[~, srcInds] = ismember(chanNames, {EEGep.chanlocs.labels});
perm = [1 3 2 4 5 6]; % Subject 2 exchanges Cz and Pz

A = eye(6) + 0.1 * ((1:6)' * [1 -0.5 0.25 -0.2 0.15 -0.1]);
W = inv(A);
A2 = A(perm, :);
W2 = W(:, perm);

% Octave-compatible checks for eeg_getdatact (steps 5, 6) and std_readfile/std_readdata (steps 8, 9).
levels2 = [15 25 35 45 55 65]';
clean2 = levels2 - A(:, 1) * (W(1, :) * levels2);

E1 = pop_select(EEGep, 'trial', 1:4);
E1.data = repmat(single(10:10:60)', [1 E1.pnts E1.trials]);
E1.chanlocs = E1.chanlocs(srcInds);
E1.nbchan = 6;
E1.icasphere = eye(6);
E1.icaweights = W;
E1.icawinv = A;
E1.icachansind = 1:6;
E1.icaact = [];

E2 = E1;
E2.data = repmat(single(levels2(perm)), [1 E2.pnts E2.trials]);
E2.chanlocs = E1.chanlocs(perm);
E2.icaweights = W2;
E2.icawinv = A2;

allocs = eeg_mergelocs(E1.chanlocs, E2.chanlocs);
[~, locAllocs] = ismember(lower({allocs.labels}), lower(chanNames));
gotInterp = eeg_getdatact(E2, 'channel', [2 3], 'rmcomps', 1, 'interp', allocs);
expectedInterp = clean2(locAllocs([2 3]));
assert(max(abs(double(gotInterp(:, 1, 1)) - expectedInterp)) < 1e-4);

% Unlocated channel absent from Subject 2 (placed second or last in merged montage).
exgLoc = allocs(1);
fn = fieldnames(exgLoc);
for iFn = 1:length(fn), exgLoc.(fn{iFn}) = []; end
exgLoc.labels = 'EXG1';
for exgPos = [2 7]
  if exgPos == 2
    allocsExg = [allocs(1) exgLoc allocs(2:end)];
  else
    allocsExg = [allocs exgLoc];
  end
  gotExgAll = eeg_getdatact(E2, 'rmcomps', 1, 'interp', allocsExg);
  assert(size(gotExgAll, 1) == 7 && all(gotExgAll(exgPos, :) == 0));
  [~, locExg] = ismember(lower(chanNames), lower({allocsExg.labels}));
  assert(max(abs(double(gotExgAll(locExg, 1, 1)) - clean2)) < 1e-4);
  gotExgSub = eeg_getdatact(E2, 'channel', locExg([2 3]), 'rmcomps', 1, 'interp', allocsExg);
  assert(max(abs(double(gotExgSub(:, 1, 1)) - clean2([2 3]))) < 1e-4);
  % 1:6 is also every channel of this dataset, but only the first 6 of the 7 montage channels.
  gotExgFirst = eeg_getdatact(E2, 'channel', 1:6, 'rmcomps', 1, 'interp', allocsExg);
  assert(isequal(gotExgFirst, gotExgAll(1:6, :, :)), 'Channels 1:6 of a 7-channel montage expected');
end

gotSub = eeg_getdatact(E2, 'channel', [2 3], 'rmcomps', 1);
expectedSub = clean2(perm([2 3]));
assert(max(abs(double(gotSub(:, 1, 1)) - expectedSub)) < 1e-4);

octFolder = tempname;
mkdir(octFolder);
octCleanup = onCleanup(@() rmdir(octFolder, 's'));

% Also test .dat transposed float file subset branch in eeg_getdatact.
E2dat = E2;
datFile = fullfile(octFolder, 'E2.dat');
fid = fopen(datFile, 'wb', 'ieee-le');
fwrite(fid, reshape(E2.data, 6, [])', 'float32');
fclose(fid);
E2dat.filepath = octFolder;
E2dat.filename = 'E2.set';
E2dat.data = 'E2.dat';
gotDat = eeg_getdatact(E2dat, 'channel', [2 3], 'rmcomps', 1, 'verbose', 'off');
assert(max(abs(double(gotDat(:, 1, 1)) - expectedSub)) < 1e-4);

% Old subset file detection via whos('-file', ...) in Octave and MATLAB.
oldFile = fullfile(octFolder, 'oldsubj.dattimef');
oldStruct = struct();
oldStruct.labels = {'Cz', 'Pz'};
oldStruct.chan2 = single(ones(4, 5, 2));
oldStruct.chan3 = single(2 * ones(4, 5, 2));
oldStruct.freqs = 1:4;
oldStruct.times = 1:5;
oldStruct.parameters = {'cycles', 0};
oldStruct.datatype = 'TIMEF';
oldStruct.trialinfo = struct('type', {'a', 'a'});
save('-v6', oldFile, '-struct', 'oldStruct');
failedOld = false;
try
  std_readfile(oldFile, 'channels', {'Pz'});
catch ME
  failedOld = ~isempty(strfind(ME.message, 'recompute'));
end
assert(failedOld, 'Expected old subset file error from std_readfile');
clear octCleanup

% std_savedat uses datetime, which Octave lacks.
if exist('OCTAVE_VERSION', 'builtin')
  return
end

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));

% Build constant-level STUDY (for ERP and ERP image) and sample-data STUDY (for ERSP).
levels = {[10 20 30 40 50 60]', [15 25 35 45 55 65]'};
constDir = fullfile(folder, 'const');
erspDir = fullfile(folder, 'ersp');
mkdir(constDir);
mkdir(erspDir);

ALLEEGc = struct([]);
ALLEEGe = struct([]);
for s = 1:2
  ord = 1:6;
  if s == 2, ord = perm; end
  Wcur = W;
  Acur = A;
  if s == 2
    Wcur = W2;
    Acur = A2;
  end

  Ec = pop_select(EEGep, 'trial', 1:20);
  Ec.data = repmat(single(levels{s}(ord)), [1 Ec.pnts Ec.trials]);
  Ec.chanlocs = Ec.chanlocs(srcInds(ord));
  Ec.nbchan = 6;
  Ec.icasphere = eye(6);
  Ec.icaweights = Wcur;
  Ec.icawinv = Acur;
  Ec.icachansind = 1:6;
  Ec.icaact = [];
  Ec.reject.gcompreject = [1 0 0 0 0 0];
  Ec = eeg_checkset(Ec);
  ALLEEGc = eeg_store(ALLEEGc, pop_saveset(Ec, 'filename', sprintf('S%02d.set', s), 'filepath', constDir), s);

  Ee = pop_select(EEGep, 'trial', (s - 1) * 20 + (1:20));
  Ee.data = Ee.data(srcInds(ord), :, :);
  Ee.chanlocs = Ee.chanlocs(srcInds(ord));
  Ee.nbchan = 6;
  Ee.icasphere = eye(6);
  Ee.icaweights = Wcur;
  Ee.icawinv = Acur;
  Ee.icachansind = 1:6;
  Ee.icaact = [];
  Ee.reject.gcompreject = [1 0 0 0 0 0];
  Ee = eeg_checkset(Ee);
  ALLEEGe = eeg_store(ALLEEGe, pop_saveset(Ee, 'filename', sprintf('S%02d.set', s), 'filepath', erspDir), s);
end

cmds = {{'index' 1 'subject' 'S01' 'comps' [2 4]} {'index' 2 'subject' 'S02' 'comps' [2 4]}};
[STUDYc, ALLEEGc] = std_editset([], ALLEEGc, 'name', 'const_sub', 'updatedat', 'off', 'commands', cmds);
STUDYc.filepath = constDir;
STUDYc = pop_erpimparams(STUDYc, 'default');

[STUDYe, ALLEEGe] = std_editset([], ALLEEGe, 'name', 'ersp_sub', 'updatedat', 'off', 'commands', cmds);
STUDYe.filepath = erspDir;

erpimParams = {'nlines', 10, 'smoothing', 5};
erspParams = {'cycles', 0, 'nfreqs', 10, 'ntimesout', 10};
sets = {'channels', {'Cz'}, {'Cz', 'Pz'}, {'Pz', 'Cz'}, {'Cz', 'Pz', 'Oz'}, {'cz', 'pz'}};
interpVals = {'off', 'on'};
rmicaVals = {'off', 'on'};

for iInterp = 1:length(interpVals)
  for iRm = 1:length(rmicaVals)
    interpOpt = interpVals{iInterp};
    rmOpt = rmicaVals{iRm};

    trueSubj = zeros(6, 2);
    for s = 1:2
      if strcmp(rmOpt, 'on')
        trueSubj(:, s) = levels{s} - A(:, 1) * (W(1, :) * levels{s});
      else
        trueSubj(:, s) = levels{s};
      end
    end

    refSingleErp = struct();
    refSingleErpim = struct();
    refSingleErsp = struct();

    for iSet = 1:length(sets)
      curSet = sets{iSet};
      if ischar(curSet)
        asked = {'Cz', 'Pz', 'Oz'};
      else
        asked = curSet;
      end

      delete(fullfile(constDir, '*.dat*'));
      STUDYc.cache = [];
      [STUDYc, ALLEEGc] = std_precomp(STUDYc, ALLEEGc, curSet, ...
        'interp', interpOpt, 'rmicacomps', rmOpt, 'recompute', 'on', ...
        'erp', 'on', 'erpim', 'on', 'erpimparams', erpimParams);
      STUDYc = pop_erpimparams(STUDYc, 'default');

      delete(fullfile(erspDir, '*.dat*'));
      STUDYe.cache = [];
      [STUDYe, ALLEEGe] = std_precomp(STUDYe, ALLEEGe, curSet, ...
        'interp', interpOpt, 'rmicacomps', rmOpt, 'recompute', 'on', ...
        'ersp', 'on', 'erspparams', erspParams);

      if ischar(curSet)
        for c = 1:length(asked)
          key = lower(asked{c});
          [~, dErp] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erp', 'channels', asked(c));
          [~, dErpim] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erpim', 'channels', asked(c));
          [~, dErsp] = std_readdata(STUDYe, ALLEEGe, 'datatype', 'ersp', 'channels', asked(c));
          refSingleErp.(key) = dErp{1};
          refSingleErpim.(key) = dErpim{1};
          refSingleErsp.(key) = dErsp{1};

          cIdx = find(strcmpi(chanNames, asked{c}));
          for s = 1:2
            expVal = trueSubj(cIdx, s);
            assert(max(abs(double(dErp{1}(:, s)) - expVal)) < 1e-4);
            assert(max(abs(double(dErpim{1}(:, :, s)) - expVal), [], 'all') < 1e-4);
          end
        end
      else
        % Single-channel reads must match all-channels with difference 0 and match true level.
        for c = 1:length(asked)
          key = lower(asked{c});
          STUDYc.cache = [];
          [~, dErp] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erp', 'channels', asked(c));
          STUDYc.cache = [];
          [~, dErpim] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erpim', 'channels', asked(c));
          STUDYe.cache = [];
          [~, dErsp] = std_readdata(STUDYe, ALLEEGe, 'datatype', 'ersp', 'channels', asked(c));

          assert(isequal(dErp{1}, refSingleErp.(key)), 'Single ERP mismatch for %s', asked{c});
          assert(isequal(dErpim{1}, refSingleErpim.(key)), 'Single ERPIM mismatch for %s', asked{c});
          assert(isequal(dErsp{1}, refSingleErsp.(key)), 'Single ERSP mismatch for %s', asked{c});

          cIdx = find(strcmpi(chanNames, asked{c}));
          for s = 1:2
            expVal = trueSubj(cIdx, s);
            assert(max(abs(double(dErp{1}(:, s)) - expVal)) < 1e-4);
            assert(max(abs(double(dErpim{1}(:, :, s)) - expVal), [], 'all') < 1e-4);
          end
        end

        % Multi-channel reads together must agree within relative difference 1e-6.
        if length(asked) > 1
          STUDYc.cache = [];
          [~, mErp] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erp', 'channels', asked);
          STUDYc.cache = [];
          [~, mErpim] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erpim', 'channels', asked);
          STUDYe.cache = [];
          [~, mErsp] = std_readdata(STUDYe, ALLEEGe, 'datatype', 'ersp', 'channels', asked);

          for c = 1:length(asked)
            key = lower(asked{c});
            refE = double(refSingleErp.(key));
            gotE = reshape(double(mErp{1}(:, c, :)), size(refE));
            assert(max(abs(gotE(:) - refE(:))) / max(abs(refE(:))) < 1e-6);

            refI = double(refSingleErpim.(key));
            gotI = reshape(double(mErpim{1}(:, :, c, :)), size(refI));
            assert(max(abs(gotI(:) - refI(:))) / max(abs(refI(:))) < 1e-6);

            refT = double(refSingleErsp.(key));
            gotT = reshape(double(mErsp{1}(:, :, c, :)), size(refT));
            assert(max(abs(gotT(:) - refT(:))) / max(abs(refT(:))) < 1e-6);
          end
        end
      end
    end
  end
end

% Step 7: Read Pz, recompute with the other interp in the same session, and read Cz.
delete(fullfile(constDir, '*.dat*'));
STUDYc.cache = [];
[STUDYc, ALLEEGc] = std_precomp(STUDYc, ALLEEGc, 'channels', ...
  'interp', 'off', 'recompute', 'on', 'erpim', 'on', 'erpimparams', erpimParams);
STUDYc = pop_erpimparams(STUDYc, 'default');
[~, dPz] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erpim', 'channels', {'Pz'});
assert(max(abs(double(dPz{1}(:, :, 2)) - 35), [], 'all') < 1e-4);

delete(fullfile(constDir, '*.dat*'));
STUDYc.cache = [];
[STUDYc, ALLEEGc] = std_precomp(STUDYc, ALLEEGc, 'channels', ...
  'interp', 'on', 'recompute', 'on', 'erpim', 'on', 'erpimparams', erpimParams);
STUDYc = pop_erpimparams(STUDYc, 'default');
[~, dCz] = std_readdata(STUDYc, ALLEEGc, 'datatype', 'erpim', 'channels', {'Cz'});
assert(max(abs(double(dCz{1}(:, :, 2)) - 25), [], 'all') < 1e-4);

% Component files must keep comp2 and comp4 names when comps = [2 4].
delete(fullfile(erspDir, '*.ica*'));
STUDYe.cache = [];
[STUDYe, ALLEEGe] = std_precomp(STUDYe, ALLEEGe, 'components', ...
  'allcomps', 'off', 'recompute', 'on', ...
  'erpim', 'on', 'erpimparams', erpimParams, 'ersp', 'on', 'erspparams', erspParams);
for ext = {'.icaerpim', '.icatimef'}
  vars = whos('-file', fullfile(erspDir, ['S01' ext{1}]));
  names = {vars.name};
  assert(all(ismember({'comp2', 'comp4'}, names)) && ~any(ismember({'comp1', 'comp3'}, names)));
end

% Error 1: channel in no dataset.
failedNoDataset = false;
try
  std_precomp(STUDYc, ALLEEGc, {'Cz', 'NoSuchChan'}, 'erp', 'on', 'recompute', 'on');
catch ME
  failedNoDataset = ~isempty(strfind(ME.message, 'NoSuchChan'));
end
assert(failedNoDataset, 'Expected error for channel in no dataset');

% Error 2: channel in no file (precomputed {'Cz'} only, reading {'Pz'}).
delete(fullfile(constDir, '*.dat*'));
STUDYc.cache = [];
[STUDYc, ALLEEGc] = std_precomp(STUDYc, ALLEEGc, {'Cz'}, ...
  'interp', 'off', 'recompute', 'on', 'erpim', 'on', 'erpimparams', erpimParams);
STUDYc = pop_erpimparams(STUDYc, 'default');
failedNoFileErpim = false;
try
  std_readdata(STUDYc, ALLEEGc, 'datatype', 'erpim', 'channels', {'Pz'});
catch ME
  failedNoFileErpim = ~isempty(strfind(ME.message, 'Pz'));
end
assert(failedNoFileErpim, 'Expected error for channel in no erpim file');

delete(fullfile(erspDir, '*.dat*'));
STUDYe.cache = [];
[STUDYe, ALLEEGe] = std_precomp(STUDYe, ALLEEGe, {'Cz'}, ...
  'interp', 'off', 'recompute', 'on', 'ersp', 'on', 'erspparams', erspParams);
failedNoFileErsp = false;
try
  std_readdata(STUDYe, ALLEEGe, 'datatype', 'ersp', 'channels', {'Pz'});
catch ME
  failedNoFileErsp = ~isempty(strfind(ME.message, 'Pz'));
end
assert(failedNoFileErsp, 'Expected error for channel in no timef file');

% Error 3: old file created by renaming chan1 and chan2 to chan2 and chan3 in saved files.
delete(fullfile(constDir, '*.dat*'));
STUDYc.cache = [];
[STUDYc, ALLEEGc] = std_precomp(STUDYc, ALLEEGc, {'Cz', 'Pz'}, ...
  'interp', 'off', 'recompute', 'on', 'erpim', 'on', 'erpimparams', erpimParams);
STUDYc = pop_erpimparams(STUDYc, 'default');
sOld = load('-mat', fullfile(constDir, 'S01.daterpim'));
sOld.chan3 = sOld.chan2;
sOld.chan2 = sOld.chan1;
sOld = rmfield(sOld, 'chan1');
save('-v6', fullfile(constDir, 'S01.daterpim'), '-struct', 'sOld');
failedOldErpim = false;
try
  std_readdata(STUDYc, ALLEEGc, 'datatype', 'erpim', 'channels', {'Pz'});
catch ME
  failedOldErpim = ~isempty(strfind(ME.message, 'recompute'));
end
assert(failedOldErpim, 'Expected error for old daterpim file');

delete(fullfile(erspDir, '*.dat*'));
STUDYe.cache = [];
[STUDYe, ALLEEGe] = std_precomp(STUDYe, ALLEEGe, {'Cz', 'Pz'}, ...
  'interp', 'off', 'recompute', 'on', 'ersp', 'on', 'erspparams', erspParams);
sOldTf = load('-mat', fullfile(erspDir, 'S01.dattimef'));
sOldTf.chan3 = sOldTf.chan2;
sOldTf.chan2 = sOldTf.chan1;
sOldTf = rmfield(sOldTf, 'chan1');
save('-v6', fullfile(erspDir, 'S01.dattimef'), '-struct', 'sOldTf');
failedOldErsp = false;
try
  std_readdata(STUDYe, ALLEEGe, 'datatype', 'ersp', 'channels', {'Pz'});
catch ME
  failedOldErsp = ~isempty(strfind(ME.message, 'recompute'));
end
assert(failedOldErsp, 'Expected error for old dattimef file');

% A result cached in the STUDY by an older reader is not used, whether its file is still valid or not.
oldReader = fullfile(folder, 'std_readdata_old.m');
newCode = fileread(which('std_readdata'));
oldCode = regexprep(newCode, '[^\n]*bigstruct\.chanorder[^\n]*\n', '');
assert(length(oldCode) < length(newCode));
fid = fopen(oldReader, 'w'); fwrite(fid, oldCode); fclose(fid);
addpath(folder);
[STUDYe, ALLEEGe] = std_precomp(STUDYe, ALLEEGe, {'Cz', 'Pz'}, ...
  'interp', 'off', 'recompute', 'on', 'erp', 'on', 'spec', 'on', 'specparams', {'specmode', 'fft'}, ...
  'ersp', 'on', 'erspparams', erspParams);
STUDYall = STUDYe;
for measure = {'erp', 'spec', 'ersp', 'itc'}
  STUDYe.cache = [];
  [~, dNew] = std_readdata(STUDYe, ALLEEGe, 'datatype', measure{1}, 'channels', {'Pz'});
  [STUDYold, dOld] = std_readdata_old(STUDYe, ALLEEGe, 'datatype', measure{1}, 'channels', {'Pz'});
  assert(isequal(dNew, dOld) && length(STUDYold.cache) == 2);
  for s = 1:2, STUDYold.cache(s).data{1}{1}(:) = -1; end
  [~, dOld] = std_readdata_old(STUDYold, ALLEEGe, 'datatype', measure{1}, 'channels', {'Pz'});
  assert(all(dOld{1}(:) == -1), 'The older reader must use its own cache');
  [~, dGot] = std_readdata(STUDYold, ALLEEGe, 'datatype', measure{1}, 'channels', {'Pz'});
  assert(isequal(dGot, dNew), 'A result cached by an older reader must not be used');
  STUDYall.cache = [STUDYall.cache STUDYold.cache];
end
save('-v6', fullfile(erspDir, 'S01.dattimef'), '-struct', 'sOldTf');
for ext = {'.daterp', '.datspec'} % with interp on, develop could save the channels in another order
  sOld = rmfield(load('-mat', fullfile(erspDir, ['S01' ext{1}])), 'chanorder');
  sOld.labels([2 3]) = sOld.labels([3 2]);
  save('-v6', fullfile(erspDir, ['S01' ext{1}]), '-struct', 'sOld');
end
for measure = {'erp', 'spec', 'ersp', 'itc'}
  failedCached = false;
  try
    std_readdata(STUDYall, ALLEEGe, 'datatype', measure{1}, 'channels', {'Pz'});
  catch ME
    failedCached = ~isempty(strfind(ME.message, 'recompute'));
  end
  assert(failedCached, 'Expected error for an old %s file even with its result in the cache', measure{1});
end
rmpath(folder);

% Channel numbers in any order give the same files as the channel names. As in std_precomp, the
% parfor loop of std_ersp must not open a pool of workers.
numDir = fullfile(folder, 'num');
mkdir(numDir);
numFile = fullfile(numDir, 'S01');
numArgs = {'recompute', 'on', 'trialinfo', STUDYc.datasetinfo(1).trialinfo, 'fileout'};
try
  poolSettings = parallel.Settings;
  poolAuto = poolSettings.Pool.AutoCreate;
  poolSettings.Pool.AutoCreate = false;
catch
  poolSettings = [];
end
numError = [];
try
  for asked = {[4 2 3], [2 3 4], {'Oz', 'Cz', 'Pz'}}
    std_erpimage(ALLEEGc(1), 'channels', asked{1}, numArgs{:}, numFile, 'nlines', 10, 'smoothing', 5);
    std_ersp(ALLEEGe(1), 'channels', asked{1}, numArgs{:}, numFile, erspParams{:});
    gotIm = std_readfile([numFile '.daterpim'], 'channels', {'Cz', 'Pz', 'Oz'});
    gotTf = load('-mat', [numFile '.dattimef']);
    assert(isequal(gotTf.labels, {'Cz', 'Pz', 'Oz'}));
    for c = 1:3
      assert(max(abs(reshape(double(gotIm{1}(:, :, c)), [], 1) - levels{1}(c + 1))) < 1e-4);
      oneIm = std_readfile([numFile '.daterpim'], 'channels', gotTf.labels(c));
      assert(max(abs(double(oneIm{1}(:)) - levels{1}(c + 1))) < 1e-4);
      std_ersp(ALLEEGe(1), 'channels', c + 1, numArgs{:}, [numFile '_one'], erspParams{:});
      oneTf = load('-mat', [numFile '_one.dattimef']);
      assert(isequal(gotTf.(sprintf('chan%d', c)), oneTf.chan1));
    end
  end
  noLocsTf = pop_select(ALLEEGe(1), 'channel', 1:3);
  noLocsTf.chanlocs = [];
  std_ersp(noLocsTf, 'channels', [3 2], numArgs{:}, [numFile '_nolocs'], erspParams{:});
  gotTf = load('-mat', [numFile '_nolocs.dattimef']);
  assert(isequal(gotTf.labels, {'2', '3'}));
  assert(isequal(size(std_readfile([numFile '_nolocs.dattimef'], 'channels', {'3'})), [1 1]));
catch numError
end
if ~isempty(poolSettings), poolSettings.Pool.AutoCreate = poolAuto; end
if ~isempty(numError), rethrow(numError); end

% Error 4: develop named the ERP image fields after the first channels of the dataset (or of the
% interpolation montage) but saved the labels in the order asked. Its command chanall had no channels,
% and files saved before August 2019 have no such command.
for interpOpt = {'off', 'on'}
  delete(fullfile(constDir, '*.dat*'));
  STUDYc.cache = [];
  [STUDYc, ALLEEGc] = std_precomp(STUDYc, ALLEEGc, 'channels', ...
    'interp', interpOpt{1}, 'recompute', 'on', 'erpim', 'on', 'erpimparams', erpimParams);
  oldName = fullfile(constDir, 'S01.daterpim');
  sOld = rmfield(load('-mat', oldName), {'chan3', 'chan4', 'chan5', 'chan6', 'chanorder'});
  sOld.chanall = regexprep(sOld.chanall, '''channel'',\s*\[[^\]]*\]\s*,', '');
  assert(isempty(strfind(sOld.chanall, '''channel''')));
  firstTwo = sOld.labels(1:2);
  for order = {[1 2], [2 1], [1 2], [2 1]; true, true, false, false}
    sOld.labels = firstTwo(order{1});
    if ~order{2} && isfield(sOld, 'chanall'), sOld = rmfield(sOld, 'chanall'); end
    save('-v6', oldName, '-struct', 'sOld');
    for c = 1:2
      failedOrder = false;
      try
        dOld = std_readfile(oldName, 'channels', firstTwo(c));
      catch ME
        failedOrder = ~isempty(strfind(ME.message, 'recompute'));
      end
      if order{1}(1) == 1
        expVal = levels{1}(strcmp(chanNames, firstTwo{c}));
        assert(~failedOrder && max(abs(double(dOld{1}(:)) - expVal)) < 1e-4, 'Old file in order must be read');
      else
        assert(failedOrder, 'Expected error for an old file with labels in another order');
      end
    end
  end
end

% Error 5: with interp on, develop named the channels in the order of the montage but saved them in the
% order of the dataset when it had them all. Subject 2 then has Pz under the label Cz, Subject 1 is right.
% With Pz interpolated, eeg_interp puts the channels of the montage last: all channels are then right,
% but std_ersp saved Oz, C3 and C4 (the first ones) when asked Fz, Cz and Pz.
orderDir = fullfile(folder, 'order');
mkdir(orderDir);
E1r = pop_saveset(ALLEEGe(1), 'filename', 'S01.set', 'filepath', orderDir);
for noPz = [false true]
  E2r = ALLEEGe(2);
  if noPz, E2r = pop_select(E2r, 'nochannel', {'Pz'}); end
  E2r = pop_saveset(E2r, 'filename', 'S02.set', 'filepath', orderDir);
  ALLEEGr = [E1r E2r];
  [STUDYr, ALLEEGr] = std_editset([], ALLEEGr, 'name', 'order', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
  STUDYr.filepath = orderDir;
  for subSet = {'channels', {'Fz', 'Cz', 'Pz'}}
    delete(fullfile(orderDir, '*.dat*'));
    [STUDYr, ALLEEGr] = std_precomp(STUDYr, ALLEEGr, subSet{1}, 'interp', 'on', 'recompute', 'on', 'erp', 'on', ...
      'spec', 'on', 'specparams', {'specmode', 'fft'}, 'ersp', 'on', 'erspparams', erspParams);
    for ext = {'.daterp', '.datspec', '.dattimef'}
      for s = 1:2
        oldName = fullfile(orderDir, sprintf('S%02d%s', s, ext{1}));
        newData = std_readfile(oldName, 'channels', {'Cz'});
        sOld = rmfield(load('-mat', oldName), {'chanorder', 'datastamp'});
        isWrong = s == 2 && (~noPz || (iscell(subSet{1}) && strcmp(ext{1}, '.dattimef')));
        if isWrong, [sOld.chan2, sOld.chan3] = deal(sOld.chan3, sOld.chan2); end
        save('-v6', oldName, '-struct', 'sOld');
        failedOrder = false;
        try
          oldData = std_readfile(oldName, 'channels', {'Cz'});
        catch ME
          failedOrder = ~isempty(strfind(ME.message, 'recompute'));
        end
        assert(failedOrder == isWrong, 'S%02d%s: only an old file in the wrong order must be refused', s, ext{1});
        if ~isWrong, assert(isequal(oldData, newData)); end
        % asked for again, a wrong file is computed again and a right one (marked here) is reused
        if ~isWrong, sOld.chan2 = sOld.chan2 + 1; save('-v6', oldName, '-struct', 'sOld'); end
        expData = double(newData{1}) + ~isWrong;
        if ~strcmp(ext{1}, '.dattimef')
          newArgs = {'channels', {'Cz'}, 'interp', eeg_mergelocs(ALLEEGr.chanlocs), 'savetrials', 'on', ...
            'trialinfo', STUDYr.datasetinfo(s).trialinfo, 'fileout', oldName(1:end-length(ext{1}))};
          if strcmp(ext{1}, '.daterp'), gotData = std_erp(ALLEEGr(s), newArgs{:});
          else gotData = std_spec(ALLEEGr(s), newArgs{:}, 'specmode', 'fft');
          end
          assert(max(abs(double(gotData(:)) - expData(:))) < 1e-4, 'S%02d%s: Cz expected', s, ext{1});
        else
          [STUDYr, ALLEEGr] = std_precomp(STUDYr, ALLEEGr, subSet{1}, 'interp', 'on', 'ersp', 'on', 'erspparams', erspParams);
        end
        gotData = std_readfile(oldName, 'channels', {'Cz'});
        assert(max(abs(double(gotData{1}(:)) - expData(:))) < 1e-4, 'S%02d%s: Cz expected in the file', s, ext{1});
      end
    end
  end
end

% Channel numbers of a dataset without channel locations: the numbers are the labels.
noLocs = ALLEEGc(1);
noLocs.chanlocs = [];
noLocs.urchanlocs = [];
noLocs = eeg_checkset(noLocs);
noLocs = pop_saveset(noLocs, 'filename', 'S01.set', 'filepath', numDir);
noLocsFile = fullfile(numDir, 'nolocs');
for asked = {[2 3], [4 2 3]}
  names = arrayfun(@int2str, asked{1}, 'UniformOutput', false);
  std_erpimage(noLocs, 'channels', asked{1}, numArgs{:}, noLocsFile, 'nlines', 10, 'smoothing', 5);
  gotIm = std_readfile([noLocsFile '.daterpim'], 'channels', names);
  for c = 1:length(names)
    oneIm = std_readfile([noLocsFile '.daterpim'], 'channels', names(c));
    assert(max(abs(double(oneIm{1}(:)) - levels{1}(asked{1}(c)))) < 1e-4);
    assert(max(abs(reshape(double(gotIm{1}(:, :, c)), [], 1) - levels{1}(asked{1}(c)))) < 1e-4);
  end
end

% STUDY where Subject 2 lacks Pz: error when asking only {'Pz'} with interp off,
% and reading {'Pz'} alone returns Subject 1 when {'Cz', 'Pz'} or all channels were computed.
noPzDir = fullfile(folder, 'nopz');
mkdir(noPzDir);
E1n = ALLEEGc(1);
E1n = pop_saveset(E1n, 'filename', 'S01.set', 'filepath', noPzDir);
E2n = pop_select(ALLEEGc(2), 'nochannel', {'Pz'});
E2n = pop_saveset(E2n, 'filename', 'S02.set', 'filepath', noPzDir);
ALLEEGn = [E1n E2n];
[STUDYn, ALLEEGn] = std_editset([], ALLEEGn, 'name', 'nopz', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
STUDYn.filepath = noPzDir;

% The request stops before it writes a file or changes the parallel pool setting. Each measure is
% asked alone, because the subjects are not computed in the same order for all of them.
request = {'interp', 'off', 'recompute', 'on', 'specparams', {'specmode', 'fft'}, ...
  'erpimparams', erpimParams, 'erspparams', erspParams};
[STUDYn, ALLEEGn] = std_precomp(STUDYn, ALLEEGn, 'channels', request{:}, 'erp', 'on', 'spec', 'on', 'erpim', 'on', 'ersp', 'on');
readBytes = @(f) fileread(fullfile(noPzDir, f.name));
filesBefore = dir(fullfile(noPzDir, '*.dat*'));
bytesBefore = arrayfun(readBytes, filesBefore, 'UniformOutput', false);
assert(length(filesBefore) == 8);
hasPool = ~isempty(which('gcp'));
if hasPool
  poolSettings = parallel.Settings;
  poolAuto = poolSettings.Pool.AutoCreate;
end
for measure = {'erp', 'spec', 'erpim', 'ersp'}
  if hasPool, poolSettings.Pool.AutoCreate = true; end
  failedSubjMissing = false;
  try
    std_precomp(STUDYn, ALLEEGn, {'Pz'}, request{:}, measure{1}, 'on');
  catch ME
    failedSubjMissing = ~isempty(strfind(ME.message, 'Pz')) && ...
      ~isempty(strfind(ME.message, 'S02')) && ~isempty(strfind(ME.message, 'interp'));
  end
  if hasPool
    poolKept = poolSettings.Pool.AutoCreate;
    poolSettings.Pool.AutoCreate = poolAuto;
  end
  assert(failedSubjMissing, 'Expected error when a subject has none of the requested channels');
  filesAfter = dir(fullfile(noPzDir, '*.dat*'));
  assert(isequal({filesBefore.name}, {filesAfter.name}) && ...
    isequal(bytesBefore, arrayfun(readBytes, filesAfter, 'UniformOutput', false)), 'A request that stops must keep the files');
  assert(~hasPool || poolKept, 'A request that stops must not change the parallel pool setting');
end

for subSet = {'channels', {'Cz', 'Pz'}}
  delete(fullfile(noPzDir, '*.dat*'));
  STUDYn.cache = [];
  [STUDYn, ALLEEGn] = std_precomp(STUDYn, ALLEEGn, subSet{1}, ...
    'interp', 'off', 'recompute', 'on', ...
    'erp', 'on', 'erpim', 'on', 'erpimparams', erpimParams, ...
    'ersp', 'on', 'erspparams', erspParams);
  STUDYn = pop_erpimparams(STUDYn, 'default');

  [~, dErp1] = std_readdata(STUDYn, ALLEEGn, 'datatype', 'erp', 'channels', {'Pz'});
  assert(size(dErp1{1}, 2) == 1 && max(abs(double(dErp1{1}) - 30)) < 1e-4);

  [~, dErpim1] = std_readdata(STUDYn, ALLEEGn, 'datatype', 'erpim', 'channels', {'Pz'});
  assert(size(dErpim1{1}, 3) == 1 && max(abs(double(dErpim1{1}(:)) - 30)) < 1e-4);

  [~, dErsp1] = std_readdata(STUDYn, ALLEEGn, 'datatype', 'ersp', 'channels', {'Pz'});
  assert(size(dErsp1{1}, 3) == 1);
end

% Subject 2 has only one of the channels computed, and none of the three channels read together.
noneDir = fullfile(folder, 'none');
mkdir(noneDir);
E1o = pop_saveset(ALLEEGc(1), 'filename', 'S01.set', 'filepath', noneDir);
E2o = pop_select(ALLEEGc(2), 'channel', {'Fz', 'C3', 'C4'});
E2o = pop_saveset(E2o, 'filename', 'S02.set', 'filepath', noneDir);
ALLEEGo = [E1o E2o];
[STUDYo, ALLEEGo] = std_editset([], ALLEEGo, 'name', 'none', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
STUDYo.filepath = noneDir;
[STUDYo, ALLEEGo] = std_precomp(STUDYo, ALLEEGo, {'Fz', 'Cz', 'Pz', 'Oz'}, ...
  'interp', 'off', 'recompute', 'on', 'erpim', 'on', 'erpimparams', erpimParams);
STUDYo = pop_erpimparams(STUDYo, 'default');
[~, dNone] = std_readdata(STUDYo, ALLEEGo, 'datatype', 'erpim', 'channels', {'Cz', 'Pz', 'Oz'});
for c = 1:3
  got = double(dNone{1}(:, :, c, :));
  assert(max(abs(got(:) - levels{1}(c + 1))) < 1e-4, 'Subject 1 alone expected for Cz, Pz and Oz');
end

% Unlocated channel EXG1 absent from Subject 2 with interp on:
% 2 places of EXG1 (second and last) x 2 channel sets (all and {'Cz', 'Pz'}) x 4 measures = 16 cases.
exgBase = pop_select(EEGep, 'trial', 1:20);
exgBase.chanlocs = exgBase.chanlocs(srcInds);
exgBase.data = repmat(single(10:10:60)', [1 exgBase.pnts exgBase.trials]);
exgBase.nbchan = 6;
exgBase.icasphere = [];
exgBase.icaweights = [];
exgBase.icawinv = [];
exgBase.icachansind = [];
exgBase.icaact = [];
exgBase = eeg_checkset(exgBase);

for exgPos = [2 7]
  exgDir = fullfile(folder, sprintf('exg_%d', exgPos));
  mkdir(exgDir);
  E1x = exgBase;
  exgCh = E1x.chanlocs(1);
  fn = fieldnames(exgCh);
  for iFn = 1:length(fn), exgCh.(fn{iFn}) = []; end
  exgCh.labels = 'EXG1';
  exgRow = repmat(single(70), [1 E1x.pnts E1x.trials]);
  if exgPos == 2
    E1x.chanlocs = [E1x.chanlocs(1) exgCh E1x.chanlocs(2:end)];
    E1x.data = cat(1, E1x.data(1, :, :), exgRow, E1x.data(2:end, :, :));
  else
    E1x.chanlocs = [E1x.chanlocs exgCh];
    E1x.data = cat(1, E1x.data, exgRow);
  end
  E1x.nbchan = 7;
  E1x = eeg_checkset(E1x);
  E1x = pop_saveset(E1x, 'filename', 'S01.set', 'filepath', exgDir);

  E2x = exgBase;
  E2x.chanlocs = E2x.chanlocs(perm);
  E2x.data = E2x.data(perm, :, :);
  E2x = eeg_checkset(E2x);
  E2x = pop_saveset(E2x, 'filename', 'S02.set', 'filepath', exgDir);

  ALLEEGx = [E1x E2x];
  [STUDYx, ALLEEGx] = std_editset([], ALLEEGx, 'name', 'exg_study', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
  STUDYx.filepath = exgDir;

  refExg = struct();
  for subSet = {'channels', {'Cz', 'Pz'}}
    delete(fullfile(exgDir, '*.dat*'));
    STUDYx.cache = [];
    [STUDYx, ALLEEGx] = std_precomp(STUDYx, ALLEEGx, subSet{1}, ...
      'interp', 'on', 'recompute', 'on', ...
      'erp', 'on', 'spec', 'on', 'specparams', {'specmode', 'fft'}, ...
      'erpim', 'on', 'erpimparams', erpimParams, ...
      'ersp', 'on', 'erspparams', erspParams);
    STUDYx = pop_erpimparams(STUDYx, 'default');

    for chCheck = {{'Cz', 20}, {'Pz', 30}}
      chName = chCheck{1}(1);
      chVal = chCheck{1}{2};
      STUDYx.cache = [];
      [~, xErp] = std_readdata(STUDYx, ALLEEGx, 'datatype', 'erp', 'channels', chName);
      STUDYx.cache = [];
      [~, xSpec] = std_readdata(STUDYx, ALLEEGx, 'datatype', 'spec', 'channels', chName);
      STUDYx.cache = [];
      [~, xErpim] = std_readdata(STUDYx, ALLEEGx, 'datatype', 'erpim', 'channels', chName);
      STUDYx.cache = [];
      [~, xErsp] = std_readdata(STUDYx, ALLEEGx, 'datatype', 'ersp', 'channels', chName);

      assert(size(xErp{1}, 2) == 2 && max(abs(double(xErp{1}(:)) - chVal)) < 1e-4);
      assert(size(xSpec{1}, 2) == 2);
      assert(size(xErpim{1}, 3) == 2 && max(abs(double(xErpim{1}(:)) - chVal)) < 1e-4);
      assert(size(xErsp{1}, 3) == 2);

      key = lower(chName{1});
      if ischar(subSet{1})
        refExg.erp.(key) = xErp{1};
        refExg.spec.(key) = xSpec{1};
        refExg.erpim.(key) = xErpim{1};
        refExg.ersp.(key) = xErsp{1};
      else
        assert(isequaln(xErp{1}, refExg.erp.(key)));
        assert(isequaln(xSpec{1}, refExg.spec.(key)));
        assert(isequaln(xErpim{1}, refExg.erpim.(key)));
        assert(isequaln(xErsp{1}, refExg.ersp.(key)));
      end
    end
  end
end

% One subject with two datasets, interp on: the channels asked are the first ones of the montage,
% and one dataset has exactly that many channels while the other has one more.
% Case 1: EXG1 (last) only in dataset 1. Case 2: C4 (last) missing in dataset 2.
for iCase = 1:2
  twoDir = fullfile(folder, sprintf('two_%d', iCase));
  mkdir(twoDir);
  D1 = pop_select(EEGep, 'trial', 1:20, 'channel', srcInds);
  D2 = pop_select(EEGep, 'trial', 21:40, 'channel', srcInds);
  [~, ord] = ismember(chanNames, {D1.chanlocs.labels});
  for iDat = 1:2
    if iDat == 1, D = D1; else, D = D2; end
    D.data = D.data(ord, :, :);
    D.chanlocs = D.chanlocs(ord);
    D.icasphere = [];
    D.icaweights = [];
    D.icawinv = [];
    D.icachansind = [];
    D.icaact = [];
    if iCase == 1 && iDat == 1
      D.data(7, :, :) = D.data(1, :, :);
      D.chanlocs = [D.chanlocs exgCh];
    elseif iCase == 2 && iDat == 2
      D.data(6, :, :) = [];
      D.chanlocs(6) = [];
    end
    D.nbchan = size(D.data, 1);
    D = eeg_checkset(D);
    D = pop_saveset(D, 'filename', sprintf('S01_%d.set', iDat), 'filepath', twoDir);
    if iDat == 1, D1 = D; else, D2 = D; end
  end
  ALLEEGt = [D1 D2];
  [STUDYt, ALLEEGt] = std_editset([], ALLEEGt, 'name', 'two_datasets', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S01'}});
  STUDYt.filepath = twoDir;
  asked = chanNames(1:7-iCase);
  montage = eeg_mergelocs(ALLEEGt.chanlocs);
  assert(isequal(sort(eeg_chaninds(montage, asked)), 1:length(asked)), 'The channels asked must come first');

  refTwo = struct();
  for subSet = {'channels', asked}
    delete(fullfile(twoDir, '*.dat*'));
    STUDYt.cache = [];
    [STUDYt, ALLEEGt] = std_precomp(STUDYt, ALLEEGt, subSet{1}, ...
      'interp', 'on', 'recompute', 'on', 'erp', 'on', ...
      'erpim', 'on', 'erpimparams', erpimParams, 'ersp', 'on', 'erspparams', erspParams);
    STUDYt = pop_erpimparams(STUDYt, 'default');
    for measure = {'erp', 'erpim', 'ersp'}
      for c = 1:length(asked)
        STUDYt.cache = [];
        [~, dTwo] = std_readdata(STUDYt, ALLEEGt, 'datatype', measure{1}, 'channels', asked(c));
        if ischar(subSet{1})
          refTwo.(measure{1}).(asked{c}) = dTwo{1};
        else
          assert(isequal(dTwo{1}, refTwo.(measure{1}).(asked{c})), '%s mismatch for %s', measure{1}, asked{c});
        end
      end
      STUDYt.cache = [];
      [~, mTwo] = std_readdata(STUDYt, ALLEEGt, 'datatype', measure{1}, 'channels', asked);
      for c = 1:length(asked)
        if strcmp(measure{1}, 'erp'), got = mTwo{1}(:, c); else, got = mTwo{1}(:, :, c); end
        ref = double(refTwo.(measure{1}).(asked{c}));
        assert(max(abs(double(got(:)) - ref(:))) / max(abs(ref(:))) < 1e-6, ...
          '%s mismatch for %s read with the others', measure{1}, asked{c});
      end
    end
    % The ERP image file also holds one command that loads all its channels at once.
    saved = load('-mat', fullfile(twoDir, 'S01.daterpim'));
    chanlocsforinterp = saved.chanlocsforinterp; %#ok<NASGU> used by the command
    assert(size(eval(saved.chanall), 1) == length(saved.labels), 'One row for each saved channel expected');
  end
end
