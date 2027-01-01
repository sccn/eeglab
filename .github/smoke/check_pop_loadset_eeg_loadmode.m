% Reloading with 'eeg' honors 'loadmode' and returns what the 'filename' form returns (issue 1409).
args = {'filename', 'eeglab_data.set', 'filepath', 'sample_data'};
[EEG0, fileCom] = pop_loadset(args{:});

modes = {'all', 'info', 1, 2, [1 3]};
for iMode = 1:length(modes)
  [ref, refCom] = pop_loadset(args{:}, 'loadmode', modes{iMode}, 'verbose', 'off');
  [out, com] = pop_loadset('loadmode', modes{iMode}, 'eeg', EEG0, 'verbose', 'off');
  assert(strcmp(com, refCom));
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

% A default reload must not add implicit options to the command.
[out, com] = pop_loadset('eeg', EEG0);
assert(strcmp(com, fileCom));
assert(isequal(out.data, EEG0.data));

% The dataset still determines the file when other file options are present.
[out, com] = pop_loadset('eeg', EEG0, 'filename', 'unused.set', 'filepath', 'other');
assert(strcmp(com, fileCom));
assert(isequal(out, EEG0));
