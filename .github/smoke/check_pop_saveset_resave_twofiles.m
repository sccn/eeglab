% A resave keeps the format of the dataset on disk.
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
file = fullfile(folder, 's.set');
args = {'filename', 's.set', 'filepath', folder};
sample = eeg_emptyset;
sample.data = single(reshape(0:19, 2, 10));
sample.srate = 100;
sample = eeg_checkset(sample);
out = pop_saveset(sample, args{:}, 'savemode', 'twofiles');
expected = sample.data + 100;
out.data = expected;
out.saved = 'no';
out = pop_saveset(out, 'savemode', 'resave');
S = load('-mat', file);
if isfield(S, 'EEG'), S = S.EEG; end
assert(strcmp(S.data, 's.fdt') && strcmp(S.datfile, 's.fdt'));
assert(strcmp(out.datfile, 's.fdt') && isequal(out.data, expected));
fid = fopen(fullfile(folder, 's.fdt'), 'r', 'ieee-le');
values = fread(fid, [2 10], 'float32=>single');
extra = fread(fid, 1, 'uint8');
fclose(fid);
assert(isequal(values, expected) && isempty(extra));
loaded = pop_loadset(args{:});
assert(isequal(loaded.data, expected));

out.saved = 'no';
out = pop_saveset(out, 'savemode', 'resave');
S = load('-mat', file);
if isfield(S, 'EEG'), S = S.EEG; end
assert(strcmp(S.data, 's.fdt') && strcmp(S.datfile, 's.fdt'));

% Make s.fdt visible to the info loader's relative file lookup.
addpath(folder);
restorePath = onCleanup(@() rmpath(folder));
info = pop_loadset(args{:}, 'loadmode', 'info');
clear restorePath
assert(strcmp(info.data, 's.fdt'));
info.setname = 'Renamed';
info.saved = 'no';
pop_saveset(info, 'savemode', 'resave');
S = load('-mat', file);
if isfield(S, 'EEG'), S = S.EEG; end
assert(strcmp(S.data, 's.fdt') && strcmp(S.datfile, 's.fdt'));
assert(strcmp(S.setname, 'Renamed'));

epochs = eeg_emptyset;
epochs.data = reshape(0:59, 2, 10, 3);
epochs.srate = 100;
epochs = eeg_checkset(epochs);
args = {'filename', 'epochs.set', 'filepath', folder};
out = pop_saveset(epochs, args{:}, 'savemode', 'twofiles');
expected = reshape(100:159, 2, 10, 3);
out.data = expected;
out.saved = 'no';
out = pop_saveset(out, 'savemode', 'resave');
assert(isequal(out.data, expected));
assert(strcmp(out.datfile, 'epochs.fdt'));
loaded = pop_loadset(args{:});
assert(isequal(loaded.data, expected));

out = pop_saveset(sample, 'filename', 'one.set', 'filepath', folder, 'savemode', 'onefile');
out.data = sample.data + 100;
out.saved = 'no';
pop_saveset(out, 'savemode', 'resave');
S = load('-mat', fullfile(folder, 'one.set'));
if isfield(S, 'EEG'), S = S.EEG; end
assert(isequal(S.data, out.data) && isempty(S.datfile));
assert(~exist(fullfile(folder, 'one.fdt'), 'file'));
