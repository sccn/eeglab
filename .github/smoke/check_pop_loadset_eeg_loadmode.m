% Reloading with 'eeg' honors 'loadmode' and returns what the 'filename' form returns (issue 1409).
args = {'filename', 'eeglab_data.set', 'filepath', 'sample_data', 'verbose', 'off'};
EEG0 = pop_loadset(args{:});

modes = {'all', 'info', 1, 2, [1 3]};
for iMode = 1:length(modes)
  ref = pop_loadset(args{:}, 'loadmode', modes{iMode});
  out = pop_loadset('eeg', EEG0, 'loadmode', modes{iMode}, 'verbose', 'off');
  assert(isequal(out, ref));
  if isnumeric(modes{iMode})
    assert(isequal(out.data, EEG0.data(modes{iMode}, :)));
    assert(out.nbchan == length(modes{iMode}));
  end
end

% 'info' returns the name of the data file, which still loads from the dataset folder
out = pop_loadset('eeg', EEG0, 'loadmode', 'info', 'verbose', 'off');
assert(strcmp(out.data, 'eeglab_data.fdt'));
assert(strcmp(out.filename, 'eeglab_data.set'));
assert(strcmp(out.filepath, 'sample_data'));
assert(isequal(eeg_getdatact(out), EEG0.data));

% default reload is unchanged for the data
out = pop_loadset('eeg', EEG0, 'verbose', 'off');
assert(isequal(out.data, EEG0.data));
