% Reloading with 'eeg' keeps the file name and folder (issue 1408).
E0 = pop_loadset('filename', 'eeglab_data.set', 'filepath', 'sample_data');
E1 = pop_loadset('eeg', E0);
assert(strcmp(E1.filename, 'eeglab_data.set'));
assert(strcmp(E1.filepath, 'sample_data'));
E2 = pop_loadset('eeg', E1);
assert(strcmp(E2.filename, E0.filename));
assert(strcmp(E2.filepath, E0.filepath));
assert(isequal(E2.data, E0.data));

% A channel selection still applies on reload.
E3 = pop_loadset('eeg', E0, 'loadmode', 2);
assert(isequal(E3.data, E0.data(2,:)));
assert(strcmp(E3.chanlocs(1).labels, E0.chanlocs(2).labels));
assert(strcmp(E3.filename, E0.filename));
