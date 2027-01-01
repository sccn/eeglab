% A changed PAC request must agree with a fresh computation on the same trials.
% std_savedat needs datetime, which Octave lacks (#1340).
if exist('OCTAVE_VERSION', 'builtin')
  return
end

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
EEG = pop_select(EEGep, 'trial', 1:20);
EEG.filepath = folder;
EEG.filename = 'S1.set';
EEG = eeg_checkset(EEG);
L = {EEG.chanlocs.labels};
chan = {'channels1', L(1), 'channels2', L(2)};
comp = {'components1', 1, 'components2', 2};
opt = {'freqphase', 10, 'nfreqs', 4, 'timesout', -200:50:1000, 'freqs', [20 40]};
changes = {
  chan, 'freqs',     [25 45]
  chan, 'freqphase', 12
  chan, 'nfreqs',    6
  chan, 'channels2', L(3)
  chan, 'rmcomps',   1
  comp, 'freqs',     [25 45]
};
for k = 1:size(changes, 1)
  request = [changes{k,1} opt];
  std_pac(EEG, request{:}, 'recompute', 'on');
  key = changes{k,2};
  idx = find(strcmp(request, key));
  if isempty(idx)
    request = [request changes(k,2:3)];
  else
    request{idx+1} = changes{k,3};
  end
  [got, axis1, axis2, params] = std_pac(EEG, request{:});
  [ref, refAxis1, refAxis2, expected] = std_pac(EEG, request{:}, 'recompute', 'on');
  assert(isequal(size(got), size(ref)), key);
  assert(isequaln(got, ref), 'PAC differs after changing %s (max magnitude error %g)', ...
    key, max(abs(abs(got(:)) - abs(ref(:)))));
  assert(isequaln(axis1, refAxis1) && isequaln(axis2, refAxis2) && isequaln(params, expected), key);
end

% Doubling the samples must double the peak, even with the same filename.
file = fullfile(folder, 'S1.datpac');
fresh = std_pac(EEG, chan{:}, opt{:}, 'recompute', 'on');
saved = load('-mat', file);
doubled = EEG;
doubled.data = EEG.data * 2;
doubled.icaact = [];
doubled = eeg_checkset(doubled);
scaled = check_fresh(doubled, chan, opt);
assert(abs(max(abs(scaled(:))) / (2 * max(abs(fresh(:)))) - 1) < 1e-5);

% A marked value distinguishes reuse from an identical recomputation.
saved.chan1_2_pac(1) = 12345;
std_savedat(file, saved);
hit = std_pac(EEG, chan{:}, opt{:});
assert(hit(1) == 12345);
[hit, ~, ~, params] = std_pac(EEG, chan{:}, opt{:}, 'getparams', 'on');
assert(hit(1) == 12345 && isequaln(params.times, saved.times));
assert(isempty(std_pac(doubled, chan{:}, opt{:}, 'getparams', 'on')));
assert(isequaln(load('-mat', file), saved));
changed = std_pac(EEG, chan{:}, opt{:}, 'rmcomps', 1);
assert(changed(1) ~= 12345);
std_savedat(file, saved);
changed = std_pac(EEG, chan{:}, opt{:}, 'interp', EEG.chanlocs);
assert(changed(1) ~= 12345);
std_savedat(file, saved);
assert(isequaln(std_pac(EEG, chan{:}, opt{:}, 'recompute', 'on'), fresh));
for missing = {{'rmcomps', 'interp'}, {'parameters'}, {'times'}, {'freqs'}, {'pacinput'}}
  std_savedat(file, rmfield(saved, missing{1}));
  assert(isequaln(std_pac(EEG, chan{:}, opt{:}), fresh));
end

% Keep the default file present while saving and rereading two custom pairs.
custom = fullfile(folder, 'custom');
pairs = {'channels1', L(1), 'channels2', L(2:3), 'outputfile', custom};
std_savedat([custom '.datpac'], saved); % Only the first pair is present.
both = std_pac(EEG, pairs{:}, opt{:});
assert(isequaln(squeeze(both(1,1,:,:)), fresh));
file = [custom '.datpac'];
saved = load('-mat', file);
saved.chan1_2_pac(2,3) = 12345;
std_savedat(file, saved);
both = std_pac(EEG, pairs{:}, opt{:});
assert(both(1,1,2,3) == 12345);
subset = std_pac(EEG, chan{:}, opt{:}, 'outputfile', custom, ...
  'timerange', saved.times([3 6]), 'freqrange', saved.freqs([2 3]));
assert(isequaln(subset, double(saved.chan1_2_pac(2:3,3:6))));

% A saved pair can still be used when only another pair's signal changed.
other = EEG;
other.data(3,:,:) = other.data(3,:,:) * 2;
other.icaact = [];
other = eeg_checkset(other);
hit = std_pac(other, chan{:}, opt{:}, 'outputfile', custom);
assert(hit(2,3) == 12345);
assert(isequaln(check_fresh(other, chan, opt), fresh));

% Change trial count, sampling rate and epoch limits under the same name.
fewer = pop_select(EEG, 'trial', 1:10);
fewer.filename = EEG.filename;
fewer.filepath = folder;
check_fresh(fewer, chan, opt);
check_fresh(EEG, chan, opt);
timed = EEG;
timed.srate = EEG.srate + 1;
timed.xmax = timed.xmin + (EEG.pnts-1) / timed.srate;
timed = eeg_checkset(timed);
check_fresh(timed, chan, opt);
timed.xmin = timed.xmin + 0.05;
timed.xmax = timed.xmax + 0.05;
timed = eeg_checkset(timed);
check_fresh(timed, chan, opt);

file = fullfile(folder, 'S1.icapac');
std_pac(EEG, comp{:}, opt{:}, 'recompute', 'on');
saved = load('-mat', file);
saved.comp1_2_pac(1) = 12345;
std_savedat(file, saved);
hit = std_pac(EEG, comp{:}, opt{:});
assert(hit(1) == 12345);
weighted = EEG;
weighted.icaweights = EEG.icaweights * 2;
weighted.icaact = [];
weighted = eeg_checkset(weighted);
weighted.icaact = [];
check_fresh(weighted, comp, opt);

% Keep the same header in memory while replacing the samples on disk.
file = fullfile(folder, 'S1.datpac');
saveopts = {'filename', EEG.filename, 'filepath', folder, 'savemode', 'twofiles'};
pop_saveset(EEG, saveopts{:});
info = pop_loadset('filename', EEG.filename, 'filepath', folder, 'loadmode', 'info');
assert(ischar(info.data));
std_pac(EEG, chan{:}, opt{:}, 'recompute', 'on');
saved = load('-mat', file);
saved.chan1_2_pac(1) = 12345;
std_savedat(file, saved);
hit = std_pac(info, chan{:}, opt{:});
assert(hit(1) == 12345);
pop_saveset(doubled, saveopts{:});
assert(isequaln(check_fresh(info, chan, opt), scaled));

% A custom component file must coexist with channel and default component files.
[ref, refAxis1, refAxis2, expected] = std_pac(EEG, comp{:}, opt{:}, 'recompute', 'on');
defaultFile = fullfile(folder, 'S1.icapac');
defaultData = load('-mat', defaultFile);
channelData = load('-mat', [custom '.datpac']);
[got, axis1, axis2, params] = std_pac(EEG, comp{:}, opt{:}, 'outputfile', custom);
assert(isequaln(got, ref), 'Custom output changed the requested component PAC');
assert(isequaln(axis1, refAxis1) && isequaln(axis2, refAxis2) && isequaln(params, expected));
assert(isequaln(channelData, load('-mat', [custom '.datpac'])));
assert(isequaln(defaultData, load('-mat', defaultFile)));
file = [custom '.icapac'];
saved = load('-mat', file);
names = fieldnames(saved);
assert(isequal(names(endsWith(names, '_pac')), {'comp1_2_pac'}));
saved.comp1_2_pac(1) = 12345;
std_savedat(file, saved);
hit = std_pac(EEG, comp{:}, opt{:}, 'outputfile', custom);
assert(hit(1) == 12345);
% New weights or samples must refresh the custom component file only.
for dataset = {weighted, doubled}
  std_savedat(file, saved);
  assert(~isequaln(check_fresh(dataset{1}, comp, [opt {'outputfile', custom}]), ref));
end
assert(isequaln(channelData, load('-mat', [custom '.datpac'])));
assert(isequaln(defaultData, load('-mat', defaultFile)));

multi = fullfile(folder, 'multi');
both = std_pac(EEG, 'components1', [1 2], 'components2', 3, opt{:}, 'outputfile', multi);
assert(isequal(size(both), [2 1 4 25]));
saved = load('-mat', [multi '.icapac']);
names = fieldnames(saved);
assert(isequal(sort(names(endsWith(names, '_pac'))), {'comp1_3_pac'; 'comp2_3_pac'}));
assert(isequaln(squeeze(both(1,1,:,:)), double(saved.comp1_3_pac)));
assert(isequaln(squeeze(both(2,1,:,:)), double(saved.comp2_3_pac)));

message = '';
try
  std_pac(EEG, comp{:}, 'channels1', L(1), opt{:}, 'outputfile', custom);
catch err
  message = err.message;
end
assert(strcmp(message, 'Cannot compute PAC for components and channels at the same time'));

% Restoring FPz moves F3 and Fz from rows 2 and 3 to rows 3 and 4.
L = EEG.chanlocs;
M = pop_select(EEG, 'nochannel', {'FPz'});
I = eeg_interp(M, L, 'spherical');
pair = {'channels1', {'F3'}, 'channels2', {'Fz'}};
other = {'channels1', {'EOG1'}, 'channels2', {'F3'}};
force = [opt {'recompute', 'on'}];
file = fullfile(folder, 'S1.datpac');
[ref, a, b] = std_pac(M, pair{:}, force{:});
[got, c, d] = std_pac(M, pair{:}, 'interp', L, force{:});
saved = load('-mat', file);
assert(isequal(size(got), [4 25]) && ~isreal(got) && all(isfinite(got(:))));
assert(isequal(got, ref) && isequal(c, a) && isequal(d, b), ...
  'Restoring FPz changed F3 and Fz PAC (max magnitude error %g)', max(abs(abs(got(:)) - abs(ref(:)))));
assert(isequal(double(saved.chan3_4_pac), ref));
assert(isequal(saved.chanlabels1, {'F3'}) && isequal(saved.chanlabels2, {'Fz'}));
[direct, c, d] = std_pac(I, pair{:}, force{:});
assert(isequal(direct, ref) && isequal(c, a) && isequal(d, b));
assert(~isequal(got, std_pac(I, other{:}, force{:})));

% A file with only the old row numbers must miss, even for getparams.
std_pac(I, other{:}, 'interp', L, force{:});
request = [pair {'interp', L} opt];
[miss, ~, ~, params] = std_pac(M, request{:}, 'getparams', 'on');
assert(isempty(miss) && ~isempty(params) && ~ismember('chan3_4_pac', who('-file', file)));
assert(isequal(std_pac(M, request{:}), ref));

% Changing F3 under the same filename must invalidate the interpolated pair.
doubled = M;
doubled.data(2,:,:) = M.data(2,:,:) * 2;
doubled.icaact = [];
doubled = eeg_checkset(doubled);
assert(isempty(std_pac(doubled, request{:}, 'getparams', 'on')));
check_fresh(doubled, pair, [{'interp', L} opt]);

std_pac(I, 'channels1', {'EOG1','F3'}, 'channels2', {'F3','Fz'}, 'interp', L, force{:});
saved = load('-mat', file);
saved.chan3_4_pac(1) = 12345;
std_savedat(file, saved);
hit = std_pac(M, request{:});
assert(hit(1) == 12345);
assert(isequal(std_pac(M, request{:}, 'getparams', 'on'), hit));

assert(isequal(std_pac(M, 'channels1', 2, 'channels2', 3, 'interp', L, force{:}), ref));
restored = {'channels1', {'FPz'}, 'channels2', {'Fz'}};
assert(isequal(std_pac(M, restored{:}, 'interp', L, force{:}), std_pac(I, restored{:}, force{:})));
swapped = L;
swapped([3 4]) = L([4 3]);
assert(isequal(std_pac(EEG, pair{:}, 'interp', swapped, force{:}), ref));

% A missing EOG1 without coordinates must not shift the recorded signals.
M = pop_select(EEG, 'nochannel', {'EOG1'});
for phase = {'Fz', L(end).labels}
  pair = {'channels1', {'F3'}, 'channels2', phase};
  [ref, a, b] = std_pac(M, pair{:}, force{:});
  [got, c, d] = std_pac(M, pair{:}, 'interp', L, force{:});
  assert(isequal(got, ref) && isequal(c, a) && isequal(d, b), ...
    'Missing EOG1 changed F3 and %s PAC (max magnitude error %g)', ...
    phase{1}, max(abs(abs(got(:)) - abs(ref(:)))));
  assert(isequal(std_pac(M, pair{:}, 'interp', L, opt{:}, 'getparams', 'on'), ref));
end
clear cleanup

function got = check_fresh(dataset, pair, opt)
  [got, axis1, axis2, params] = std_pac(dataset, pair{:}, opt{:});
  [ref, a, b, expected] = std_pac(dataset, pair{:}, opt{:}, 'recompute', 'on');
  assert(isequaln(got, ref), 'Cached PAC differs from fresh PAC (max magnitude error %g)', ...
    max(abs(abs(got(:)) - abs(ref(:)))));
  assert(isequaln({axis1, axis2, params}, {a, b, expected}));
end
