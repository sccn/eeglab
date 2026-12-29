% Loading selected channels clears both ICA channel lists (issue 1406).
samplePath = fullfile(pwd, 'sample_data');
SUB = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', samplePath, 'loadmode', [2 3], 'verbose', 'off');
assert(SUB.nbchan == 2);
assert(isempty(SUB.icachansind));
assert(isempty(SUB.chaninfo.icachansind));
assert(isempty(SUB.icaweights));

% The same with the dataset check switched off.
SUBoff = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', samplePath, 'loadmode', [2 3], 'check', 'off', 'verbose', 'off');
assert(isempty(SUBoff.icachansind));
assert(isempty(SUBoff.chaninfo.icachansind));

% Loading all channels keeps the full list in both fields.
assert(isequal(EEGep.icachansind, 1:32));
assert(isequal(EEGep.chaninfo.icachansind, EEGep.icachansind));
