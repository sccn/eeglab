if ~exist('EEGep', 'var')
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end

n = EEGep.trials;
rev = n:-1:1;
assert(isequal(eeg_getdatact(EEGep, 'trialindices', rev), EEGep.data(:,:,end:-1:1)));
for indices = {rev', [2:n 1], [1 1 3:n], 1:n, (1:n)', [3 2]}
  order = indices{1};
  assert(isequal(eeg_getdatact(EEGep, 'trialindices', order), EEGep.data(:,:,order)));
end
assert(isequal(eeg_getdatact(EEGep), EEGep.data));

E = EEGep;
E.icaact = [];
activations = eeg_getdatact(E, 'component', 1:size(E.icaweights, 1));
for cached = [false true]
  if cached, E.icaact = activations; end
  components = eeg_getdatact(E, 'component', [1 3]);
  actual = eeg_getdatact(E, 'component', [1 3], 'trialindices', rev);
  assert(isequal(actual, components(:,:,rev)));
end
cleaned = eeg_getdatact(EEGep, 'rmcomps', 1);
assert(isequal(eeg_getdatact(EEGep, 'rmcomps', 1, 'trialindices', rev), cleaned(:,:,rev)));

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
E = EEGep;
E.filepath = folder;
for ext = {'.fdt', '.dat'}
  E.data = ['epochs' ext{1}];
  raw = EEGep.data(:,:);
  if strcmp(ext{1}, '.dat'), raw = raw'; end
  fid = fopen(fullfile(folder, E.data), 'wb', 'ieee-le');
  assert(fid ~= -1);
  count = fwrite(fid, raw, 'float32');
  fclose(fid);
  assert(count == numel(raw));
  assert(isequal(eeg_getdatact(E, 'trialindices', rev, 'verbose', 'off'), EEGep.data(:,:,rev)));
end
clear cleanup

E1 = pop_select(EEGep, 'trial', 1:4);
E2 = pop_select(EEGep, 'trial', 5:8);
actual = eeg_getdatact([E1 E2], 'trialindices', {4:-1:1, 4:-1:1});
assert(isequal(actual, cat(3, E1.data(:,:,4:-1:1), E2.data(:,:,4:-1:1))));
