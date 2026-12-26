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
clear interpCleanup reuseCleanup;
