% Reloading with 'eeg' honors 'verbose', 'off' and still prints by default (issue 1359).
outFileOff = evalc('EEG0 = pop_loadset(''filename'', ''eeglab_data.set'', ''filepath'', ''sample_data'', ''verbose'', ''off'');');
assert(isempty(strfind(outFileOff, 'pop_loadset(): loading file')));

outDefault = evalc('[EEG1, com1] = pop_loadset(''eeg'', EEG0);');
assert(~isempty(strfind(outDefault, 'pop_loadset(): loading file')));
assert(isequal(EEG1.data, EEG0.data));
assert(~isempty(com1));

outOn = evalc('EEG2 = pop_loadset(''eeg'', EEG0, ''verbose'', ''on'');');
assert(~isempty(strfind(outOn, 'pop_loadset(): loading file')));
assert(isequal(EEG2.data, EEG0.data));

outOff = evalc('[EEG3, com3] = pop_loadset(''eeg'', EEG0, ''verbose'', ''off'');');
assert(isempty(strfind(outOff, 'pop_loadset(): loading file')));
assert(isequal(EEG3.data, EEG0.data));
assert(~isempty(strfind(com3, '''verbose''')));
