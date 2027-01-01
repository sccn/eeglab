% Reload history should name the file and replay the selected channels.
expected = 'EEG = pop_loadset(''filename'',''eeglab_data.set'',''filepath'',''sample_data'');';
[EEG0, fileCom] = pop_loadset('filename', 'eeglab_data.set', 'filepath', 'sample_data');
[EEG1, com1] = pop_loadset('eeg', EEG0);
assert(strcmp(com1, expected), 'Unexpected reload command (%d characters)', length(com1));
eval(com1);
assert(isequal(EEG.data, EEG0.data, EEG1.data));

calls = {{'eeg', EEG0, 'loadmode', [1 3]}, {'loadmode', [1 3], 'eeg', EEG0}};
for k = 1:length(calls)
  [selected, com] = pop_loadset(calls{k}{:});
  assert(~isempty(strfind(com, '''loadmode''')));
  assert(isempty(strfind(com, '''eeg''')));
  eval(com);
  assert(EEG.nbchan == 2);
  assert(isequal(EEG.data, selected.data, EEG0.data([1 3], :)));
end

[~, quietCom] = pop_loadset('eeg', EEG0, 'verbose', 'off');
assert(~isempty(strfind(quietCom, '''verbose'',''off''')));
[~, legacyCom] = pop_loadset('eeglab_data.set', 'sample_data');
assert(strcmp(fileCom, expected));
assert(strcmp(legacyCom, expected));
