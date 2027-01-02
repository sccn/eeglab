% Smoke checks for the reuse of STUDY measure files (issue 1257): a file is kept,
% refused or computed again when another STUDY, the trial labels, the ICA weights,
% the interpolation target or unsaved data are involved. MATLAB only, because
% std_savedat uses datetime. Each section below starts from the same datasets.
if exist('OCTAVE_VERSION', 'builtin'), return; end

% 2 subjects (6 channels, 18 trials, 6 components), with 2 conditions each.
% Condition b is 3 times larger than a, and subject S02 twice larger than S01.
reuseDir = tempname; mkdir(reuseDir);
reuseCleanup = onCleanup(@() rmdir(reuseDir, 's'));
Ebase = pop_select(EEGep, 'channel', 1:6, 'trial', 1:18);
Ebase.icasphere = eye(6);
Ebase.icaweights = EEGep.icaweights(1:6, 1:6);
Ebase.icawinv = pinv(Ebase.icaweights);
Ebase.icachansind = 1:6;
Ebase.icaact = [];
Ebase.reject.gcompreject = zeros(1, 6);
Ebase = eeg_checkset(Ebase);
setNames = { 'S01a' 'S01b' 'S02a' 'S02b' };
gains = [1 3 2 6];
ALLset = [];
for k = 1:4
  E = Ebase; E.data = E.data * gains(k); E.icaact = [];
  E = pop_saveset(eeg_checkset(E), 'filename', [setNames{k} '.set'], 'filepath', reuseDir, 'savemode', 'twofiles');
  ALLset = eeg_store(ALLset, E, k);
end
[STUDY0, ALLEEG0] = std_editset([], ALLset, 'name', 'reuse', 'updatedat', 'off', 'commands', { ...
  {'index', 1, 'subject', 'S01', 'condition', 'a', 'group', 'g1'}, {'index', 2, 'subject', 'S01', 'condition', 'b', 'group', 'g1'}, ...
  {'index', 3, 'subject', 'S02', 'condition', 'a', 'group', 'g2'}, {'index', 4, 'subject', 'S02', 'condition', 'b', 'group', 'g2'} });
STUDY0.filepath = reuseDir;
STUDY0 = std_makedesign(STUDY0, ALLEEG0, 1, 'variable1', 'condition', 'values1', { 'a' 'b' }, 'variable2', 'none', 'subjselect', { 'S01' 'S02' });
STUDY0 = std_makedesign(STUDY0, ALLEEG0, 2, 'variable1', 'group', 'values1', { 'g1' 'g2' }, 'variable2', 'none', 'subjselect', { 'S01' 'S02' });
STUDY0.currentdesign = 1;
reuseLabels = { ALLEEG0(1).chanlocs.labels };
readErp = @(STUDY, ALLEEG, design) std_readdata(STUDY, ALLEEG, 'channels', reuseLabels(1), 'datatype', 'erp', 'design', design);
s01erp = fullfile(reuseDir, 'S01.daterp');

%% 1. A request for one measure keeps the files of another STUDY in the same folder
[STUDY1, ALLEEG1] = std_editset([], ALLEEG0(1), 'name', 'one', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'X01'}});
[STUDY2, ALLEEG2] = std_editset([], ALLEEG0(2), 'name', 'two', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'X01'}});
[STUDY2, ALLEEG2] = std_precomp(STUDY2, ALLEEG2, 'channels', 'spec', 'on');
specBefore = dir(fullfile(reuseDir, 'X01.datspec'));
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, 'channels', 'erp', 'on');
specAfter = dir(fullfile(reuseDir, 'X01.datspec'));
assert(isequal(specBefore, specAfter) && ~isempty(specAfter));
[~, specOther] = std_readdata(STUDY2, ALLEEG2, 'channels', reuseLabels(1), 'datatype', 'spec');
assert(~isempty(specOther{1}));

%% 2. An older topography file with only some components is computed again
topoFile = fullfile(reuseDir, 'S01a.icatopo');
std_topo(ALLEEG0(1), 1, 'recompute', 'on');
oldTopo = rmfield(load('-mat', topoFile), 'datastamp');
std_savedat(topoFile, oldTopo);
std_topo(ALLEEG0(1), 1:6);
assert(isequal(size(std_readtopo(ALLEEG0, 1, 1:6), 1), 6));
oldTopo = rmfield(load('-mat', topoFile), 'datastamp'); % complete older file: kept
std_savedat(topoFile, oldTopo);
std_topo(ALLEEG0(1), 1:6);
assert(~isfield(load('-mat', topoFile), 'datastamp'));

%% 3. New trial labels: refused when reading, updated without computing again
[STUDY1, ALLEEG1] = std_precomp(STUDY0, ALLEEG0, 'channels', 'erp', 'on', 'recompute', 'on');
[~, erpOld] = readErp(STUDY1, ALLEEG1, 1);
[STUDY1, ALLEEG1] = std_editset(STUDY1, ALLEEG1, 'updatedat', 'off', 'commands', { {'index', 1, 'condition', 'b'}, {'index', 2, 'condition', 'a'} });
STUDY1.cache = [];
refused = '';
try, readErp(STUDY1, ALLEEG1, 1); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'trial labels')) && ~isempty(strfind(refused, 'run std_precomp again')));
[~, erpGroup] = readErp(STUDY1, ALLEEG1, 2); % the design by group does not use them
assert(~isempty(erpGroup{1}));
valuesBefore = load('-mat', s01erp, 'chan1', 'date', 'datastamp');
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, 'channels', 'erp', 'on');
assert(isequaln(valuesBefore, load('-mat', s01erp, 'chan1', 'date', 'datastamp')));
[~, erpNew] = readErp(STUDY1, ALLEEG1, 1);
assert(isequaln(erpNew{1}(:,1), erpOld{2}(:,1)) && isequaln(erpNew{2}(:,1), erpOld{1}(:,1)));
assert(isequaln(erpNew{1}(:,2), erpOld{1}(:,2)));

%% 4. The STUDY cache follows the measure file
[STUDY1, ALLEEG1] = std_precomp(STUDY0, ALLEEG0, 'channels', 'erp', 'on', 'recompute', 'on');
[STUDYcache, erpOld] = readErp(STUDY1, ALLEEG1, 1);
assert(~isempty(STUDYcache.cache));
std_precomp(STUDYcache, ALLEEG1, 'channels', 'erp', 'on', 'erpparams', { 'rmbase' [-200 0] }); % outputs not kept
[STUDYcache, erpNew] = readErp(STUDYcache, ALLEEG1, 1);
[~, erpDisk] = readErp(STUDY1, ALLEEG1, 1);
assert(isequaln(erpNew, erpDisk) && ~isequaln(erpNew, erpOld));
delete(s01erp);
refused = '';
try, readErp(STUDYcache, ALLEEG1, 1); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'not found')));

%% 5. The scale of the ICA weights and small changes count, rounding noise does not
compFile = fullfile(reuseDir, 'ica.icaspec');
std_spec(ALLEEG0(1), 'components', 1:6, 'fileout', fullfile(reuseDir, 'ica'), 'recompute', 'on');
E = ALLEEG0(1); E.icaweights(2,:) = E.icaweights(2,:) * 2; E.icawinv = pinv(E.icaweights * E.icasphere);
[okIca, msgIca] = std_checkstamp(compFile, E);
assert(~okIca && strcmp(msgIca, 'set1.ica'));
E = ALLEEG0(1); E.icaweights(1) = E.icaweights(1) + 5e-6 * max(abs(E.icaweights(1,:)));
[okIca, msgIca] = std_checkstamp(compFile, E);
assert(~okIca && strcmp(msgIca, 'set1.ica'));
E = ALLEEG0(1);
for k = 1:20 % eeg_checkset scales the components again each time their activity is computed
  scaling = sqrt(mean(E.icawinv.^2))';
  E.icaweights = bsxfun(@times, E.icaweights, scaling); E.icawinv = pinv(E.icaweights * E.icasphere);
  assert(std_checkstamp(compFile, E));
end

%% 6. First rejected component and moved interpolation target are seen when reading
[STUDY1, ALLEEG1] = std_precomp(STUDY0, ALLEEG0, 'channels', 'erp', 'on', 'recompute', 'on');
ALLEEG1(1).reject.gcompreject(1) = 1;
[~, erpNew] = readErp(STUDY1, ALLEEG1, 1); % components are not removed: the mark changes nothing
assert(~isempty(erpNew{1}));
ALLEEG1(1).reject.gcompreject(1) = 0;
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, 'channels', 'erp', 'on', 'rmicacomps', 'on');
readErp(STUDY1, ALLEEG1, 1);
ALLEEG1(1).reject.gcompreject(1) = 1;
refused = '';
try, readErp(STUDY1, ALLEEG1, 1); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'set1.rejected')));

interpDir = tempname; mkdir(interpDir);
interpCleanup = onCleanup(@() rmdir(interpDir, 's'));
E = Ebase; E.icaweights = []; E.icasphere = []; E.icawinv = []; E.icachansind = []; E.reject.gcompreject = [];
ALLint = pop_saveset(pop_select(E, 'nochannel', 3), 'filename', 'I01.set', 'filepath', interpDir);
ALLint(2) = pop_saveset(E, 'filename', 'I02.set', 'filepath', interpDir);
[STUDYint, ALLint] = std_editset([], ALLint, 'name', 'interp', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'I01'}, {'index', 2, 'subject', 'I02'}});
[STUDYint, ALLint] = std_precomp(STUDYint, ALLint, 'channels', 'interp', 'on', 'erp', 'on');
readI01 = @(ALLEEG) std_readdata(STUDYint, ALLEEG, 'channels', reuseLabels(3), 'datatype', 'erp', 'subject', 'I01');
readI01(ALLint);
ALLint(2).chanlocs(3).X = ALLint(2).chanlocs(3).X + 20;
refused = '';
try, readI01(ALLint); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'I01.daterp')) && ~isempty(strfind(refused, 'opt.interp')));

%% 7. ERP images are read from disk: unsaved data must be saved first
imageOpts = { 'channels', 'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 } };
readImage = @(STUDY, ALLEEG) std_readdata(STUDY, ALLEEG, 'channels', reuseLabels(1), 'datatype', 'erpim');
[STUDY1, ALLEEG1] = std_precomp(STUDY0, ALLEEG0, imageOpts{:}, 'recompute', 'on');
[~, imageOld] = readImage(STUDY1, ALLEEG1);
ALLEEG1(1).data = ALLEEG1(1).data * 2; ALLEEG1(1).icaact = [];
for saved = { 'yes' 'no' } % the flag may not have been changed
  ALLEEG1(1).saved = saved{1};
  refused = '';
  try, std_precomp(STUDY1, ALLEEG1, imageOpts{:}); catch ME, refused = ME.message; end
  assert(~isempty(strfind(refused, 'S01a.set')) && ~isempty(strfind(refused, 'not saved')));
end
ALLEEG1(1) = pop_saveset(ALLEEG1(1), 'filename', 'S01a.set', 'filepath', reuseDir, 'savemode', 'twofiles');
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, imageOpts{:});
[~, imageNew] = readImage(STUDY1, ALLEEG1);
assert(max(abs(imageNew{1}(:,:,1) - 2 * imageOld{1}(:,:,1)), [], 'all') < 1e-4);
assert(isequaln(imageNew{1}(:,:,2), imageOld{1}(:,:,2)));
pop_saveset(ALLEEG0(1), 'filename', 'S01a.set', 'filepath', reuseDir, 'savemode', 'twofiles');

%% 8. std_erp and std_spec return the same samples when they reuse a file
for savetrials = { 'on' 'off' }
  for what = { 'channels' 'components' }
    if strcmp(what{1}, 'channels'), which1 = reuseLabels; else, which1 = 1:6; end
    direct = { what{1}, which1, 'fileout', fullfile(reuseDir, 'direct'), 'savetrials', savetrials{1} };
    [erpOn, timesOn]   = std_erp(ALLEEG0(1), direct{:}, 'recompute', 'on');
    [erpOff, timesOff] = std_erp(ALLEEG0(1), direct{:}, 'recompute', 'off');
    assert(isequal([size(erpOn, 1) size(erpOn, 2)], [6 EEGep.pnts]));
    assert(isnumeric(erpOff) && isequaln(erpOn, erpOff) && isequal(timesOn, timesOff));
    [specOn, freqsOn]   = std_spec(ALLEEG0(1), direct{:}, 'recompute', 'on');
    [specOff, freqsOff] = std_spec(ALLEEG0(1), direct{:}, 'recompute', 'off');
    assert(isnumeric(specOff) && isequaln(specOn, specOff) && isequal(freqsOn, freqsOff));
  end
end

%% 9. Spectra of continuous data: the windows have the labels of their dataset
contSet = []; groups = { 'g1' 'g2' };
for k = 1:2
  E = pop_select(EEG, 'channel', 1:4, 'time', [0 10]);
  E.data = E.data * k;
  contSet = eeg_store(contSet, pop_saveset(E, 'filename', sprintf('C%02d.set', k), 'filepath', reuseDir), k);
end
[STUDY9, ALLEEG9] = std_editset([], contSet, 'name', 'cont', 'updatedat', 'off', 'commands', { ...
  {'index', 1, 'subject', 'C01', 'group', 'g1'}, {'index', 2, 'subject', 'C02', 'group', 'g2'} });
STUDY9.filepath = reuseDir;
STUDY9 = std_makedesign(STUDY9, ALLEEG9, 1, 'variable1', 'group', 'values1', groups, 'variable2', 'none', 'subjselect', { 'C01' 'C02' });
readSpec = @(STUDY) std_readdata(STUDY, ALLEEG9, 'channels', { ALLEEG9(1).chanlocs(1).labels }, 'datatype', 'spec', 'design', 1);
contFile = fullfile(reuseDir, 'C01.datspec');
for specmode = { 'psd' 'fft' }
  specOpts = { 'channels', 'spec', 'on', 'specparams', { 'specmode' specmode{1} } };
  STUDY10 = std_precomp(STUDY9, ALLEEG9, specOpts{:}, 'recompute', 'on');
  [~, specOld] = readSpec(STUDY10); % a new file is read
  fileOld = load('-mat', contFile);
  assert(length(fileOld.trialinfo) > 2 && ~isempty(specOld{1}));
  STUDY10 = std_precomp(STUDY10, ALLEEG9, specOpts{:});
  assert(isequaln(fileOld, load('-mat', contFile))); % and reused
  STUDY11 = std_editset(STUDY10, ALLEEG9, 'updatedat', 'off', 'commands', { {'index', 1, 'group', 'g2'}, {'index', 2, 'group', 'g1'} });
  STUDY11.cache = [];
  olderFile = rmfield(fileOld, { 'datastamp' 'trialsource' });
  for older = [true false]
    if older, std_savedat(contFile, olderFile); readSpec(STUDY10); else, std_savedat(contFile, fileOld); end
    refused = '';
    try, readSpec(STUDY11); catch ME, refused = ME.message; end
    assert(~isempty(strfind(refused, 'trial labels')));
  end
  STUDY11 = std_precomp(STUDY11, ALLEEG9, specOpts{:});
  fileNew = load('-mat', contFile);
  assert(isequaln(fileNew.chan1, fileOld.chan1) && all(strcmp({ fileNew.trialinfo.group }, 'g2')));
  [~, specNew] = readSpec(STUDY11);
  assert(isequaln(specNew{1}, specOld{2}) && isequaln(specNew{2}, specOld{1}));
end

%% 10. Values that sort the trials of an ERP image
E = Ebase; E.event = []; E.urevent = []; E.epoch = [];
for k = 1:E.trials
  E.event(k).type = 'cue'; E.event(k).epoch = k; E.event(k).rt = 300 + k;
  E.event(k).latency = (k - 1) * E.pnts + 1 - E.xmin * E.srate;
end
E = pop_saveset(eeg_checkset(E, 'eventconsistency'), 'filename', 'R01.set', 'filepath', reuseDir);
makeStudy = @(E) std_editset([], E, 'name', 'rt', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'R01'}});
readImage = @(STUDY, ALLEEG) std_readdata(STUDY, ALLEEG, 'channels', reuseLabels(1), 'datatype', 'erpim');
sortOpts = { 'channels', 'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 'sorttype' 'cue' 'sortfield' 'rt' } };
sortFile = fullfile(reuseDir, 'R01.daterpim');
[STUDY1, ALLEEG1] = makeStudy(E);
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, sortOpts{:}, 'recompute', 'on');
[~, imageOld] = readImage(STUDY1, ALLEEG1);
fileOld = load('-mat', sortFile);
for k = 1:E.trials, E.event(k).rt = 319 - k; end
E = pop_saveset(E, 'filename', 'R01.set', 'filepath', reuseDir);
[STUDY1, ALLEEG1] = makeStudy(E);
for older = [true false]
  if older, std_savedat(sortFile, rmfield(fileOld, 'datastamp')); else, std_savedat(sortFile, fileOld); end
  refused = '';
  try, readImage(STUDY1, ALLEEG1); catch ME, refused = ME.message; end
  assert(~isempty(strfind(refused, 'sorting the trials')));
end
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, sortOpts{:});
fileNew = load('-mat', sortFile);
infoPos = find(strcmp(fileNew.parameters, 'trialinfo'));
assert(isequal(fileNew.date, fileOld.date) && isequal(fileNew.events, 318:-1:301));
assert(isequaln(fileNew.parameters{infoPos + 1}, fileNew.trialinfo));
[~, imageNew] = readImage(STUDY1, ALLEEG1);
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, sortOpts{:}, 'recompute', 'on');
[~, imageForced] = readImage(STUDY1, ALLEEG1);
assert(isequaln(imageNew, imageForced) && ~isequaln(imageNew, imageOld));
sortOpts{5} = { 'nlines' 5 'smoothing' 2 'sorttype' 'resp' 'sortfield' 'latency' };
respLat = 32 + 2 * ((1:E.trials) - 3); respLat(2:3) = 32 + [-0.004 0.004]; % swapped: same hundredths of a sample
for swap = [false true]
  if swap, respLat([2 3]) = respLat([3 2]); end
  E = Ebase; E.event = []; E.urevent = []; E.epoch = [];
  for k = 1:2 * E.trials
    trial = ceil(k / 2); isResp = mod(k, 2) == 0;
    E.event(k).type = fastif(isResp, 'resp', 'cue'); E.event(k).epoch = trial;
    E.event(k).latency = (trial - 1) * E.pnts + 1 - E.xmin * E.srate + isResp * respLat(trial);
  end
  E = pop_saveset(eeg_checkset(E, 'eventconsistency'), 'filename', 'R01.set', 'filepath', reuseDir);
  [STUDY1, ALLEEG1] = makeStudy(E);
  if ~swap
    [STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, sortOpts{:}, 'recompute', 'on');
    [~, imageOld] = readImage(STUDY1, ALLEEG1);
  end
end
refused = '';
try, readImage(STUDY1, ALLEEG1); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'sorting the trials')));
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, sortOpts{:});
[~, imageNew] = readImage(STUDY1, ALLEEG1);
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, sortOpts{:}, 'recompute', 'on');
[~, imageForced] = readImage(STUDY1, ALLEEG1);
assert(isequaln(imageNew, imageForced) && ~isequaln(imageNew, imageOld));

%% 11. ERP images of components use the ICA weights of the dataset on disk
compOpts = { 'components', 'allcomps', 'on', 'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 } };
imageFile = fullfile(reuseDir, 'I11.icaerpim');
E = pop_saveset(ALLEEG0(1), 'filename', 'I11.set', 'filepath', reuseDir, 'savemode', 'twofiles');
E = pop_loadset('filename', 'I11.set', 'filepath', reuseDir, 'loadmode', 'info');
[STUDY1, ALLEEG1] = std_editset([], E, 'name', 'ica', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'I11'}});
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, compOpts{:}, 'recompute', 'on');
imageOld = std_readfile(imageFile, 'components', 2);
swapped = ALLEEG1;
swapped.icaweights([1 2],:) = swapped.icaweights([2 1],:);
swapped.icawinv(:,[1 2]) = swapped.icawinv(:,[2 1]);
swapped.saved = 'no';
refused = '';
try, std_precomp(STUDY1, swapped, compOpts{:}, 'recompute', 'on'); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'I11.set')) && ~isempty(strfind(refused, 'not saved')));
assert(std_checkstamp(imageFile, ALLEEG1)); % still valid for the dataset on disk
swapped = pop_saveset(swapped, 'filename', 'I11.set', 'filepath', reuseDir, 'savemode', 'twofiles');
[okDisk, msgDisk] = std_checkstamp(imageFile, ALLEEG1); % older weights in memory
assert(~okDisk && strcmp(msgDisk, 'set1.ica'));
std_precomp(STUDY1, swapped, compOpts{:});
imageNew = std_readfile(imageFile, 'components', 1);
assert(isequal(size(imageNew{1}), size(imageOld{1})) && max(abs(imageNew{1}(:) - imageOld{1}(:))) < 1e-4);

%% 12. A request that fails keeps the files, a request that succeeds removes the stale ones
allOpts = { 'channels', 'erp', 'on', 'spec', 'on', 'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 } };
[STUDY1, ALLEEG1] = std_precomp(STUDY0, ALLEEG0, allOpts{:}, 'recompute', 'on');
edited = ALLEEG1; edited(1).data = edited(1).data * 2; edited(1).icaact = []; edited(1).saved = 'no';
refused = '';
try, std_precomp(STUDY1, edited, 'channels', 'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 }); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'not saved')));
for ext = { '.daterp' '.datspec' '.daterpim' }
  assert(std_checkstamp(fullfile(reuseDir, ['S01' ext{1}]), ALLEEG1(1:2)));
end
std_precomp(STUDY1, edited, 'channels', 'erp', 'on');
assert(std_checkstamp(s01erp, edited(1:2)));
assert(~exist(fullfile(reuseDir, 'S01.datspec'), 'file') && ~exist(fullfile(reuseDir, 'S01.daterpim'), 'file'));
assert(exist(fullfile(reuseDir, 'S02.datspec'), 'file') && exist(fullfile(reuseDir, 'S02.daterpim'), 'file'));

%% 13. The polarity of component ERPs follows the scalp maps of the current ICA
polSet = []; polCmd = {};
for k = 1:3 % the order of components 2 to 4 differs: datasets with the same ICA share one component
  E = Ebase; order = 1:6; order([2 k+1]) = order([k+1 2]);
  E.icaweights = E.icaweights(order,:); E.icawinv = E.icawinv(:,order); E.icaact = [];
  polSet = eeg_store(polSet, pop_saveset(eeg_checkset(E), 'filename', sprintf('P%02d.set', k), 'filepath', reuseDir), k);
  polCmd{k} = { 'index', k, 'subject', sprintf('P%02d', k), 'comps', 1 };
end
[STUDY1, ALLEEG1] = std_editset([], polSet, 'name', 'pol', 'updatedat', 'off', 'commands', polCmd);
STUDY1.filepath = reuseDir;
readComp = @(STUDY, ALLEEG) std_readdata(STUDY, ALLEEG, 'clusters', 1, 'datatype', 'erp');
[STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, 'components', 'erp', 'on', 'scalp', 'on', 'recompute', 'on');
[STUDY1, erpOld] = readComp(STUDY1, ALLEEG1);
assert(isequal(STUDY1.cluster(1).topopol(:)', [1 1 1]));
E = ALLEEG1(1); % same component with the opposite sign
E.icaweights(1,:) = -E.icaweights(1,:); E.icawinv(:,1) = -E.icawinv(:,1); E.icaact = [];
ALLEEG1 = eeg_store(ALLEEG1, pop_saveset(eeg_checkset(E), 'filename', 'P01.set', 'filepath', reuseDir), 1);
[STUDY2, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, 'components', 'erp', 'on');
refused = '';
try, readComp(STUDY2, ALLEEG1); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'P01.icatopo'))); % its scalp maps must be computed first
[STUDY2, ALLEEG1] = std_precomp(STUDY2, ALLEEG1, 'components', 'scalp', 'on');
STUDY3 = STUDY1; STUDY3.cluster = rmfield(STUDY3.cluster, 'topokey'); % saved by an older version
for STUDYtmp = { STUDY2 STUDY1 STUDY3 } % the last two hold the polarities of the previous ICA
  [STUDYpol, erpNew] = readComp(STUDYtmp{1}, ALLEEG1);
  assert(isequal(size(erpNew{1}), size(erpOld{1})) && max(abs(erpNew{1}(:) - erpOld{1}(:))) < 1e-4);
  assert(isequal(abs(diff(STUDYpol.cluster(1).topopol(:)')), [2 0]));
end

%% 14. Spectra of epochs treated as continuous: the windows have the labels of their trial
readSpec = @(STUDY) std_readdata(STUDY, ALLEEG0, 'channels', reuseLabels(1), 'datatype', 'spec', 'design', 1);
epochFile = fullfile(reuseDir, 'S01.datspec');
for specmode = { 'psd' 'fft' }
  specOpts = { 'channels', 'spec', 'on', 'specparams', { 'specmode' specmode{1} 'continuous' 'on' } };
  STUDY1 = std_precomp(STUDY0, ALLEEG0, specOpts{:}, 'recompute', 'on');
  [~, specOld] = readSpec(STUDY1);
  assert(max(abs(specOld{2}(:) - specOld{1}(:) - 20*log10(3))) < 1e-3); % condition b is 3 times a
  fileOld = load('-mat', epochFile);
  STUDY1 = std_precomp(STUDY1, ALLEEG0, specOpts{:});
  assert(isequaln(fileOld, load('-mat', epochFile)));
  olderFile = rmfield(fileOld, { 'datastamp' 'trialsource' });
  STUDY2 = std_editset(STUDY1, ALLEEG0, 'updatedat', 'off', 'commands', { {'index', 1, 'condition', 'b'}, {'index', 2, 'condition', 'a'}, ...
    {'index', 3, 'condition', 'b'}, {'index', 4, 'condition', 'a'} });
  STUDY2.cache = [];
  for older = [true false]
    if older, std_savedat(epochFile, olderFile); else, std_savedat(epochFile, fileOld); end
    [~, specGot] = readSpec(STUDY1);
    assert(isequaln(specGot, specOld));
    refused = '';
    try, readSpec(STUDY2); catch ME, refused = ME.message; end
    assert(~isempty(strfind(refused, 'trial labels')));
  end
  STUDY2 = std_precomp(STUDY2, ALLEEG0, specOpts{:});
  fileNew = load('-mat', epochFile);
  assert(isequaln(fileNew.chan1, fileOld.chan1) && isequal(fileNew.trialsource, fileOld.trialsource));
  [~, specNew] = readSpec(STUDY2);
  assert(isequaln(specNew{1}, specOld{2}) && isequaln(specNew{2}, specOld{1}));
end

% a label that differs between the trials of a dataset: each window has the one of its trial
STUDY3 = std_makedesign(STUDY0, ALLEEG0, 1, 'variable1', 'position', 'values1', { 1 2 }, 'variable2', 'none', 'subjselect', { 'S01' 'S02' });
STUDY3 = std_precomp(STUDY3, ALLEEG0, specOpts{:}, 'recompute', 'on');
[STUDY3, specOld] = readSpec(STUDY3);
fileOld = load('-mat', epochFile);
labels14 = std_combtrialinfo(STUDY3.datasetinfo, 1:2, [ALLEEG0.trials]);
assert(isequal(unique(fileOld.trialsource), 1:36) && numel(unique([labels14.position])) == 2);
assert(isequaln(fileOld.trialinfo, labels14(fileOld.trialsource)));
olderFile = rmfield(fileOld, { 'datastamp' 'trialsource' }); % one label per dataset, as before issue 1331
olderFile.trialinfo = labels14(1 + 18 * (fileOld.trialsource > 18));
std_savedat(epochFile, olderFile);
refused = '';
try, readSpec(STUDY3); catch ME, refused = ME.message; end
assert(~isempty(strfind(refused, 'trial labels')));
std_precomp(STUDY3, ALLEEG0, specOpts{:}); % computed again
[~, specNew] = readSpec(STUDY3);
assert(isequaln(specNew, specOld) && isequaln(rmfield(load('-mat', epochFile), 'parameters'), rmfield(fileOld, 'parameters'))); % they hold 'recompute'
for k = 1:18, STUDY3.datasetinfo(1).trialinfo(k).position = 3 - STUDY3.datasetinfo(1).trialinfo(k).position; end
STUDY3 = std_precomp(STUDY3, ALLEEG0, specOpts{:}); % only the labels are written
fileNew = load('-mat', epochFile);
labels14 = std_combtrialinfo(STUDY3.datasetinfo, 1:2, [ALLEEG0.trials]);
assert(isequaln(fileNew.chan1, fileOld.chan1) && isequaln(fileNew.trialinfo, labels14(fileOld.trialsource)) && ~isequaln(fileNew.trialinfo, fileOld.trialinfo));

%% 15. std_erp and std_spec save all channels or components and return the selected ones
for what = { 'channels' 'components' }
  if strcmp(what{1}, 'channels'), all6 = reuseLabels; asked = reuseLabels([4 2]); field = 'chan'; ext = 'dat';
  else, all6 = 1:6; asked = [4 2]; field = 'comp'; ext = 'ica'; end
  direct = { 'fileout', fullfile(reuseDir, 'direct'), 'savetrials', 'on' };
  for measure = { 'erp' 'psd' 'fft' }
    if strcmp(measure{1}, 'erp'), fun = @std_erp; args = direct; axisName = 'times'; fileName = [ ext 'erp' ]; lims = {};
    else, fun = @std_spec; args = [ direct { 'specmode' measure{1} } ]; axisName = 'freqs'; fileName = [ ext 'spec' ]; lims = { 'freqrange' [8 12] }; end
    fun(ALLEEG0(1), what{1}, all6, args{:}, 'recompute', 'on');
    for recompute = { 'off' 'on' }
      [vals, axisVals] = fun(ALLEEG0(1), what{1}, asked, args{:}, lims{:}, 'recompute', recompute{1});
      saved = load('-mat', fullfile(reuseDir, [ 'direct.' fileName ]));
      keep = true(1, length(saved.(axisName)));
      if ~isempty(lims), keep = saved.freqs(:)' >= 8 & saved.freqs(:)' <= 12; end
      assert(isfield(saved, [ field '6' ]) && isequal(axisVals(:), reshape(saved.(axisName)(keep), [], 1)));
      assert(isequal(size(vals), [2 sum(keep) 18]) && sum(keep) > 2);
      row1 = saved.([ field '4' ]); row2 = saved.([ field '2' ]);
      assert(isequaln(squeeze(vals(1,:,:)), row1(keep,:)) && isequaln(squeeze(vals(2,:,:)), row2(keep,:)));
    end
  end
end

%% 16. Reused scalp maps get the new trial labels
topoFile = fullfile(reuseDir, 'S01a.icatopo');
[STUDY1, ALLEEG1] = std_precomp(STUDY0, ALLEEG0, 'components', 'scalp', 'on', 'recompute', 'on');
fileOld = load('-mat', topoFile);
STUDY1 = std_editset(STUDY1, ALLEEG1, 'updatedat', 'off', 'commands', { {'index', 1, 'group', 'newG'}, {'index', 2, 'group', 'newG'} });
std_precomp(STUDY1, ALLEEG1, 'components', 'scalp', 'on');
fileNew = load('-mat', topoFile);
assert(strcmp(fileOld.trialinfo.group, 'g1') && strcmp(fileNew.trialinfo.group, 'newG'));
assert(isequaln(rmfield(fileNew, 'trialinfo'), rmfield(fileOld, 'trialinfo')));

%% 17. Data changed in memory without the saved flag: the dates of the file are not trusted
layouts = { 'onefile' 'twofiles' };
for k = 1:2
  pop_saveset(ALLEEG0(1), 'filename', sprintf('M%d.set', k), 'filepath', reuseDir, 'savemode', layouts{k});
end
pause(3.1); % the date of a more recent file is never trusted
for k = 1:2
  measureFile = fullfile(reuseDir, sprintf('M%d.daterp', k));
  loaded = pop_loadset('filename', sprintf('M%d.set', k), 'filepath', reuseDir);
  header = pop_loadset('filename', sprintf('M%d.set', k), 'filepath', reuseDir, 'loadmode', 'info');
  changed = eeg_checkset(pop_rmbase(loaded, [-125 0]));
  assert(~strcmp(changed.saved, 'no'));
  opts17 = { 'channels', reuseLabels, 'fileout', fullfile(reuseDir, sprintf('M%d', k)) };
  erpChanged = std_erp(changed, opts17{:}, 'recompute', 'on');
  assert(std_checkstamp(measureFile, changed, reuseLabels));
  [okHeader, msgHeader] = std_checkstamp(measureFile, header, reuseLabels);
  assert(~okHeader && strcmp(msgHeader, 'set1.data'));
  erpDisk = std_erp(header, opts17{:});
  assert(max(abs(erpDisk(:) - erpChanged(:))) > 1 && isequaln(erpDisk, std_erp(loaded, opts17{:}, 'recompute', 'on')));
  stamp17 = load('-mat', measureFile, 'datastamp'); % same data as in the file: its date is trusted
  assert(~isempty(regexp(stamp17.datastamp, 'set1\.setfile=\d+,[1-9]', 'once')) && std_checkstamp(measureFile, header, reuseLabels));
end

%% 18. Old activations kept in the dataset are not used
E = Ebase;
E.icaact = reshape(E.icaweights * E.icasphere * E.data(:,:), size(E.data));
E.data(:,100:200,:) = 2 * E.data(:,100:200,:);
stale = pop_saveset(eeg_checkset(E), 'filename', 'A18.set', 'filepath', reuseDir);
assert(~isempty(stale.icaact));
clean = pop_loadset('filename', 'A18.set', 'filepath', reuseDir); clean.icaact = [];
what18 = { { 'components', 1:6 } { 'channels', reuseLabels, 'rmcomps', {2} } };
for k = 1:2
  files18 = {};
  for source = { stale clean }
    out = fullfile(reuseDir, sprintf('A18_%d', numel(files18))); args = { what18{k}{:}, 'fileout', out, 'savetrials', 'on', 'recompute', 'on' };
    std_erp(source{1}, args{:});
    std_spec(source{1}, args{:}, 'specmode', 'fft');
    std_ersp(source{1}, args{:}, 'type', 'ersp', 'cycles', 0, 'nfreqs', 5, 'ntimesout', 6);
    std_erpimage(source{1}, args{:}, 'nlines', 5, 'smoothing', 2);
    files18{end+1} = out;
  end
  if k == 1, pre = 'ica'; field = 'comp1'; else, pre = 'dat'; field = 'chan1'; end
  for ext = { 'erp' 'spec' 'timef' }
    got = load('-mat', [ files18{1} '.' pre ext{1} ]); ref = load('-mat', [ files18{2} '.' pre ext{1} ]);
    if strcmp(ext{1}, 'timef') && ~isfield(got, field), field18 = [ field '_timef' ]; else, field18 = field; end
    assert(max(abs(got.(field18)(:) - ref.(field18)(:))) <= 1e-4 * max(abs(ref.(field18)(:))));
  end
end

%% 19. With savefile off, a file that is used again is not written
labels19 = @(name) struct('condition', repmat({ name }, 1, 18));
readBytes = @(name) fileread(name);
direct19 = { 'channels', reuseLabels, 'fileout', fullfile(reuseDir, 'P19'), 'savetrials', 'on' };
calls = { { @std_spec 'datspec' 'specmode' 'fft' } { @std_ersp 'dattimef' 'type' 'ersp' 'cycles' 0 'nfreqs' 5 'ntimesout' 6 } ...
  { @std_erpimage 'daterpim' 'nlines' 5 'smoothing' 2 } };
for k = 1:3
  name19 = fullfile(reuseDir, [ 'P19.' calls{k}{2} ]);
  calls{k}{1}(ALLEEG0(1), direct19{:}, calls{k}{3:end}, 'trialinfo', labels19('original'), 'recompute', 'on');
  before = readBytes(name19);
  calls{k}{1}(ALLEEG0(1), direct19{:}, calls{k}{3:end}, 'trialinfo', labels19('preview'), 'savefile', 'off');
  assert(isequal(before, readBytes(name19)));
  calls{k}{1}(ALLEEG0(1), direct19{:}, calls{k}{3:end}, 'trialinfo', labels19('preview'));
  after19 = load('-mat', name19, 'trialinfo');
  assert(strcmp(after19.trialinfo(1).condition, 'preview'));
end

%% 20. An .icaact file, as EEGLAB saved in 2008, is not used
act20 = @(E) reshape(E.icaweights * E.icasphere * E.data(:,:), size(E.data));
E = Ebase; oldAct = act20(E); actFile = fullfile(reuseDir, 'A20.icaact');
fid = fopen(actFile, 'w', 'ieee-le'); fwrite(fid, oldAct(:,:)', 'float32'); fclose(fid);
E.data(:,100:200,:) = 2 * E.data(:,100:200,:); E.icaact = [];
for name20 = { 'A20' 'B20' } % the second one has no .icaact file
  pop_saveset(eeg_checkset(E), 'filename', [ name20{1} '.set' ], 'filepath', reuseDir, 'savemode', 'twofiles');
end
actBytes = fileread(actFile);
what20 = { { 'components', 1:6 } { 'channels', reuseLabels, 'rmcomps', {2} } };
for loadmode = { 'all' 'info' }
  setA = pop_loadset('filename', 'A20.set', 'filepath', reuseDir, 'loadmode', loadmode{1});
  setB = pop_loadset('filename', 'B20.set', 'filepath', reuseDir, 'loadmode', loadmode{1});
  got = eeg_getdatact(setA, 'component', 1:6); expected = act20(E);
  assert(max(abs(got(:) - expected(:))) <= 1e-5 * max(abs(expected(:))));
  for k = 1:2
    for source = { setA setB }
      args = { what20{k}{:}, 'fileout', fullfile(reuseDir, [ 'M' source{1}.filename(1:3) ]), ...
        'savetrials', 'on', 'recompute', 'on', 'trialinfo', struct('condition', repmat({ 'a' }, 1, 18)) };
      std_erp(source{1}, args{:});
      std_spec(source{1}, args{:}, 'specmode', 'fft');
      std_ersp(source{1}, args{:}, 'type', 'ersp', 'cycles', 0, 'nfreqs', 5, 'ntimesout', 6);
      std_erpimage(source{1}, args{:}, 'nlines', 5, 'smoothing', 2);
    end
    if k == 1, pre = 'ica'; field = 'comp1'; what = 'components'; asked = 1; else, pre = 'dat'; field = 'chan1'; what = 'channels'; asked = reuseLabels(1); end
    for ext = { 'erp' 'spec' 'timef' }
      got = load('-mat', fullfile(reuseDir, [ 'MA20.' pre ext{1} ])); ref = load('-mat', fullfile(reuseDir, [ 'MB20.' pre ext{1} ]));
      if ~isfield(got, field), field20 = [ field '_timef' ]; else, field20 = field; end
      assert(max(abs(got.(field20)(:) - ref.(field20)(:))) <= 1e-5 * max(abs(ref.(field20)(:))));
    end
    got = std_readfile(fullfile(reuseDir, [ 'MA20.' pre 'erpim' ]), what, asked); ref = std_readfile(fullfile(reuseDir, [ 'MB20.' pre 'erpim' ]), what, asked);
    assert(max(abs(got{1}(:) - ref{1}(:))) <= 1e-5 * max(abs(ref{1}(:))));
  end
  got = load('-mat', fullfile(reuseDir, 'MA20.icaerp')); % direct projection, in RMS microvolt
  expected = sqrt(mean(double(setA.icawinv(:,1)).^2)) * reshape(expected(1,:,:), E.pnts, E.trials);
  assert(max(abs(got.comp1(:) - expected(:))) <= 1e-5 * max(abs(expected(:))));
end
assert(isequal(actBytes, fileread(actFile))); % the file of the user is kept
movefile(actFile, [ actFile '.old' ]);
assert(std_checkstamp(fullfile(reuseDir, 'MA20.icaerp'), setA, 1:6));
erpReused = std_erp(setA, 'components', 1, 'fileout', fullfile(reuseDir, 'MA20'), 'savetrials', 'on');
assert(isequaln(squeeze(erpReused), got.comp1));

%% 21. The dataset indices and labels are those of the STUDY that reads the file
all21 = { 'erp' 'spec' 'ersp' 'erpim' };
content21 = @(subject) arrayfun(@(x)fileread(fullfile(reuseDir, x.name)), dir(fullfile(reuseDir, [ subject '*.dat*' ])), 'uniformoutput', false);
args21 = { 'erp', 'on', 'spec', 'on', 'specparams', { 'specmode' 'fft' }, 'ersp', 'on', 'erspparams', { 'cycles' 0 'nfreqs' 5 'ntimesout' 6 }, ...
  'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 } };
for sessions = [false true] % two datasets in one file, or one file per session
  STUDY21 = STUDY0; ALL21 = ALLEEG0; order = 1:4;
  if sessions
    order = [2 1 4 3]; % the second session comes first
    [STUDY21, ALL21] = std_editset([], ALLEEG0(order), 'name', 'ses', 'updatedat', 'off', 'commands', { ...
      {'index', 1, 'subject', 'T01', 'session', 2, 'condition', 'b'}, {'index', 2, 'subject', 'T01', 'session', 1, 'condition', 'a'}, ...
      {'index', 3, 'subject', 'T02', 'session', 2, 'condition', 'b'}, {'index', 4, 'subject', 'T02', 'session', 1, 'condition', 'a'} });
    STUDY21.filepath = reuseDir;
    STUDY21 = std_makedesign(STUDY21, ALL21, 1, 'variable1', 'condition', 'values1', { 'a' 'b' }, 'variable2', 'none', 'subjselect', { 'T01' 'T02' });
  end
  [STUDY21, ALL21] = std_precomp(STUDY21, ALL21, 'channels', args21{:}, 'recompute', 'on');
  [SUB21, SUBALL21] = std_substudy(STUDY21, ALL21, 'dataset', 3:4);
  SUB21.filepath = reuseDir;
  SUB21 = std_makedesign(SUB21, SUBALL21, 1, 'variable1', 'condition', 'values1', { 'a' 'b' }, 'variable2', 'none', 'subjselect', unique({ SUB21.datasetinfo.subject }));
  for pass = 1:3 % the two STUDYs in turn. The last time, the second one has its own group names
    if pass == 3, SUB21 = std_editset(SUB21, SUBALL21, 'updatedat', 'off', 'commands', { {'index', 1, 'group', 'other'}, {'index', 2, 'group', 'other'} }); end
    before21 = content21(SUB21.datasetinfo(1).subject);
    [SUB21, SUBALL21] = std_precomp(SUB21, SUBALL21, 'channels', args21{:});
    assert(isequal(before21, content21(SUB21.datasetinfo(1).subject)) == (pass < 3)); % an index alone is not a reason to write the files
    for which21 = 1:2
      if which21 == 1, S = STUDY21; A = ALL21; else, S = SUB21; A = SUBALL21; end
      if pass == 2, S.cache = []; end
      for type21 = all21
        for single = { 'off' 'on' }
          for design = [1 NaN]
            [S, ~, ~, ~, ~, ~, ind21, info21] = std_readdata(S, A, 'channels', reuseLabels(1), 'datatype', type21{1}, 'singletrials', single{1}, 'design', design);
            [S, ~, ~, ~, ~, params21] = std_readdata(S, A, 'channels', reuseLabels(1), 'datatype', type21{1}, 'singletrials', single{1}, 'design', design);
            if ~strcmp(type21{1}, 'ersp') % these files do not have the labels in their parameters
              own = S.datasetinfo([ params21.trialinfo.index ]); % parameters of the last subject
              assert(~isempty(own) && all(strcmp({ own.subject }, S.design(1).cases.value{end})) && isequal({ own.subject }, { params21.trialinfo.subject }));
              assert(isequal({ own.group }, { params21.trialinfo.group }) && isequal({ own.session }, { params21.trialinfo.session }));
            end
            for c = 1:numel(ind21)
              own = S.datasetinfo(ind21{c}); % each trial finds its own dataset
              assert(~isempty(own) && isequal({ own.subject }, { info21{c}.subject }) && isequal({ own.condition }, { info21{c}.condition }));
              assert(isequal({ own.group }, { info21{c}.group }) && isequal({ own.session }, { info21{c}.session }));
              if ~isnan(design), assert(all(strcmp({ own.condition }, S.design(1).variable(1).value{c}))); end
            end
            if strcmp(single{1}, 'on') && ~strcmp(type21{1}, 'erpim')
              assert(numel(unique([ ind21{:} ])) == numel(S.datasetinfo) && numel([ ind21{:} ]) == 18 * numel(S.datasetinfo));
            end
          end
        end
      end
      if which21 == 1, STUDY21 = S; else, SUB21 = S; end
    end
  end
end
%% 22. A dataset saved again in the other format, in one or in two files, while the STUDY is open
modes22 = { 'twofiles' 'onefile' };
types22 = { 'erp' 'spec' 'ersp' 'erpim' };
args22  = { 'erp', 'on', 'spec', 'on', 'specparams', { 'specmode' 'fft' }, 'ersp', 'on', 'erspparams', { 'cycles' 0 'nfreqs' 5 'ntimesout' 6 }, ...
  'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 } };
other22 = fullfile(reuseDir, 'other'); mkdir(other22);
fdt22   = fullfile(reuseDir, 'S22.fdt');
save22  = @(gain, folder, mode) pop_saveset(setfield(Ebase, 'data', gain * Ebase.data), 'filename', 'S22.set', 'filepath', folder, 'savemode', mode);
read22  = @(S, A, t) std_readdata(S, A, 'channels', reuseLabels(1), 'datatype', types22{t}, 'design', NaN);
for from = 1:3 % the third time, the .set file is replaced and the .fdt file that it does not use stays
  for gain = [1 2] % same samples, then other samples
    save22(1, reuseDir, modes22{2 - mod(from, 2)});
    E = pop_loadset('filename', 'S22.set', 'filepath', reuseDir, 'loadmode', 'info');
    [S22, A22] = std_editset([], E, 'name', 's22', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'S22'}});
    S22.filepath = reuseDir;
    [S22, A22] = std_precomp(S22, A22, 'channels', args22{:}, 'recompute', 'on');
    before22 = cell(1, 4);
    for t = 1:4, [~, before22{t}] = read22(S22, A22, t); end
    if from < 3
      save22(gain, reuseDir, modes22{3-from});
    else
      save22(gain, other22, 'onefile');
      copyfile(fullfile(other22, 'S22.set'), reuseDir);
    end
    assert((exist(fdt22, 'file') == 2) == (from > 1));
    clear std_readfile; % it keeps the last ERP image
    for t = 1:4
      try
        [~, after22] = read22(S22, A22, t);
        res22 = isequaln(after22, before22{t});
      catch err22
        assert(gain == 2 && ~isempty(strfind(err22.message, 'set1.data changed')), err22.message);
        continue;
      end
      assert(gain == 1 && res22, 'The old %s file was used', types22{t});
    end
    % computed again while the STUDY is open: new values, that a dataset loaded now accepts
    if gain == 2, pause(3.1); end % the date of a more recent file is never trusted
    [S22, A22] = std_precomp(S22, A22, 'channels', args22{:});
    B22 = pop_loadset('filename', 'S22.set', 'filepath', reuseDir, 'loadmode', 'info');
    for t = [1 4]
      [~, after22] = read22(S22, A22, t);
      assert(max(abs(after22{1}(:) - gain * before22{t}{1}(:))) < 1e-4);
      [~, after22] = read22(S22, B22, t);
      assert(max(abs(after22{1}(:) - gain * before22{t}{1}(:))) < 1e-4);
    end
    if from == 2 && gain == 2 % then only the .fdt file changes
      save22(3, other22, 'twofiles');
      copyfile(fullfile(other22, 'S22.fdt'), reuseDir);
      for t = 1:4
        err22 = [];
        try, read22(S22, A22, t); catch err22, end
        assert(~isempty(err22) && ~isempty(strfind(err22.message, 'set1.data changed')), 'The old %s file was used', types22{t});
      end
    end
    delete(fullfile(reuseDir, 'S22.*'));
  end
end

%% 23. Scalp maps follow the settings of the dataset that topoplot uses
E = pop_saveset(Ebase, 'filename', 'T01.set', 'filepath', reuseDir);
[STUDY1, ALLEEG1] = std_editset([], E, 'name', 'topo', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'T01'}});
STUDY1.filepath = reuseDir;
topoArgs = { 'components' 'scalp' 'on' 'erp' 'on' };
topoFile = fullfile(reuseDir, 'T01.icatopo');
settings = { 'topoplot' { 'plotchans' 2:6 }; 'topoplot' { 'gridscale' 91 }; 'shrink' 0.2; 'nosedir' '+Y' };
for k = 1:size(settings, 1)
  [STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, topoArgs{:}, 'recompute', 'on');
  gridOld = std_readtopo(ALLEEG1, 1, 1);
  STUDYold = std_readtopoclust(STUDY1, ALLEEG1, 1); % these maps stay in the STUDY
  ALLEEG2 = ALLEEG1; ALLEEG2.chaninfo.(settings{k,1}) = settings{k,2};
  [~, gridNew] = topoplot(ALLEEG2.icawinv(:,1), ALLEEG2.chanlocs, 'verbose', 'off', 'electrodes', 'on', 'style', 'both', ...
    'plotrad', 0.55, 'intrad', 0.55, 'noplot', 'on', 'chaninfo', ALLEEG2.chaninfo);
  refused = '';
  try, std_readtopo(ALLEEG2, 1, 1); catch ME, refused = ME.message; end
  assert(~isempty(strfind(refused, 'set1.topoplot changed')));
  assert(std_checkstamp(fullfile(reuseDir, 'T01.icaerp'), ALLEEG2)); % the other measures do not use them
  STUDY2 = std_precomp(STUDYold, ALLEEG2, topoArgs{:});
  assert(isequaln(std_readtopo(ALLEEG2, 1, 1), gridNew) && ~isequaln(gridNew, gridOld));
  STUDY2 = std_readtopoclust(STUDY2, ALLEEG2, 1);
  gridClust = STUDY2.cluster(1).topoall{1} * STUDY2.cluster(1).topopol(1);
  assert(isequaln(gridClust, gridNew) && isequal(size(STUDY2.cluster(1).topo), size(gridNew)));
  topoBefore = load('-mat', topoFile);
  std_precomp(STUDY2, ALLEEG2, topoArgs{:}); % nothing changed: the file is kept
  assert(isequaln(load('-mat', topoFile), topoBefore));
end
for settings = { { 'nosedir' "+X" } { 'topoplot' { 'conv' "on" 'gridscale' 40 } } } % MATLAB strings are text
  ALLEEG2 = ALLEEG1; ALLEEG2.chaninfo.(settings{1}{1}) = settings{1}{2};
  [~, gridNew] = topoplot(ALLEEG2.icawinv(:,1), ALLEEG2.chanlocs, 'verbose', 'off', 'electrodes', 'on', 'style', 'both', ...
    'plotrad', 0.55, 'intrad', 0.55, 'noplot', 'on', 'chaninfo', ALLEEG2.chaninfo);
  delete(topoFile);
  for k = 1:2 % computed, then kept
    [~, ALLEEG2] = std_precomp(STUDY1, ALLEEG2, topoArgs{:});
    assert(isequaln(std_readtopo(ALLEEG2, 1, 1), gridNew));
    if k == 1, topoBefore = load('-mat', topoFile); else, assert(isequaln(load('-mat', topoFile), topoBefore)); end
  end
end
ALLEEG2 = ALLEEG1; ALLEEG2.chanlocs(1).labels = "A1"; ALLEEG2.event(1).type = "A1"; % text or string: same stamp
ALLEEG3 = ALLEEG1; ALLEEG3.chanlocs(1).labels = 'A1'; ALLEEG3.event(1).type = 'A1';
assert(isequal(std_datastamp('-setinfo', reuseDir, ALLEEG2), std_datastamp('-setinfo', reuseDir, ALLEEG3)));
assert(isequal(std_datastamp('-rows', { "A1" "A2" }), std_datastamp('-rows', { 'A1' 'A2' })));

%% 24. An option given as a MATLAB string has the same defaults as the text
E = pop_saveset(Ebase, 'filename', 'F01.set', 'filepath', reuseDir);
[STUDY1, ALLEEG1] = std_editset([], E, 'name', 'text', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'F01'}});
STUDY1.filepath = reuseDir;
readSpec = @(STUDY) std_readdata(STUDY, ALLEEG1, 'channels', reuseLabels(1), 'datatype', 'spec', 'design', NaN);
for specmode = { 'fft' "fft" }
  specOpts = { { 'specmode' specmode{1} } { 'specmode' specmode{1} 'logtrials' 'off' } };
  forced = cell(1, 2);
  for k = 1:2
    STUDY1 = std_precomp(STUDY1, ALLEEG1, 'channels', 'spec', 'on', 'specparams', specOpts{k}, 'recompute', 'on');
    [~, forced{k}] = readSpec(STUDY1);
  end
  assert(max(abs(forced{1}{1}(:) - forced{2}{1}(:))) > 1);
  for k = [1 2] % from one to the other, in both directions
    STUDY1 = std_precomp(STUDY1, ALLEEG1, 'channels', 'spec', 'on', 'specparams', specOpts{k});
    [~, specNew] = readSpec(STUDY1);
    assert(isequaln(specNew, forced{k}));
  end
end

%% 25. ERP images of a STUDY in another folder: % or \ in the old path, and nested folders
imArgs = { 'erpim', 'on', 'erpimparams', { 'nlines' 5 'smoothing' 2 } };
new25  = fullfile(reuseDir, 'new25');
files25 = { fullfile(new25, 'W25.daterpim') fullfile(new25, 'W25.icaerpim') };
for windows = [false true]
  old25 = fullfile(reuseDir, 'old 5% 25'); mkdir(old25);
  E = pop_saveset(Ebase, 'filename', 'W25.set', 'filepath', old25);
  for moved = [false true]
    if moved, movefile(old25, new25); E = pop_loadset('filename', 'W25.set', 'filepath', new25); end
    [S25, A25] = std_editset([], E, 'name', 's25', 'updatedat', 'off', 'commands', {{'index', 1, 'subject', 'W25'}});
    S25.filepath = E.filepath;
    if moved, before25 = cellfun(@(f) load('-mat', f), files25, 'uniformoutput', false); end
    [S25, A25] = std_precomp(S25, A25, 'channels', imArgs{:});
    [S25, A25] = std_precomp(S25, A25, 'components', 'allcomps', 'on', imArgs{:});
    if windows && ~moved % the same files, as Windows writes them
      winSet = 'C:\Users\me\50%\W25.set';
      for ext = { '.daterpim' '.icaerpim' }
        file25 = fullfile(old25, [ 'W25' ext{1} ]);
        s = load('-mat', file25); fields = fieldnames(s);
        for f = fields(~cellfun(@isempty, regexp(fields, '^(chan|comp)(\d+|all)$')))'
          s.(f{1}) = strrep(s.(f{1}), vararg2str(s.datafiles), vararg2str({ winSet }));
          assert(~isempty(strfind(s.(f{1}), '''C:\\Users\\me\\50%%\\W25.set''')));
        end
        s.datafiles = { winSet };
        std_savedat(file25, s);
      end
    end
  end
  assert(isequaln(before25, cellfun(@(f) load('-mat', f), files25, 'uniformoutput', false))); % reused
  image25 = cell(2, 3);
  for k = 1:2 % reused, then computed again in the new folder
    clear std_readfile; % it keeps the last ERP image
    [~, image25{k,1}] = std_readdata(S25, A25, 'channels', reuseLabels(1), 'datatype', 'erpim', 'design', NaN);
    [~, image25{k,2}] = std_readdata(S25, A25, 'channels', reuseLabels(1:3), 'datatype', 'erpim', 'design', NaN);
    image25{k,3} = std_readfile(files25{2}, 'components', 2);
    [S25, A25] = std_precomp(S25, A25, 'channels', imArgs{:}, 'recompute', 'on');
    [S25, A25] = std_precomp(S25, A25, 'components', 'allcomps', 'on', imArgs{:}, 'recompute', 'on');
  end
  assert(isequaln(image25(1,:), image25(2,:)));
  rmdir(new25, 's');
end
% n/N25.set and n/n/N25.set move to n/n/N25.set and n/n/n/N25.set
top25 = fullfile(reuseDir, 'n'); mkdir(fullfile(top25, 'n'));
E1 = pop_saveset(Ebase, 'filename', 'N25.set', 'filepath', top25);
E2 = pop_saveset(setfield(Ebase, 'data', 2 * Ebase.data), 'filename', 'N25.set', 'filepath', fullfile(top25, 'n'));
std_erpimage([E1 E2], 'channels', reuseLabels, 'fileout', fullfile(top25, 'M25'), 'nlines', 5, 'smoothing', 2, ...
  'trialinfo', struct('condition', repmat({ 'a' }, 1, 36)));
clear std_readfile;
nested25 = std_readfile(fullfile(top25, 'M25.daterpim'), 'channels', reuseLabels(1));
movefile(top25, new25); mkdir(top25); movefile(new25, fullfile(top25, 'n'));
clear std_readfile;
assert(isequaln(nested25, std_readfile(fullfile(top25, 'n', 'M25.daterpim'), 'channels', reuseLabels(1))));

clear interpCleanup reuseCleanup;
