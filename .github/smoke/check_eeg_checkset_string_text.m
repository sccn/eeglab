% Channel labels and dataset names must survive text validation.
c = eeg_checkchanlocs(struct('labels', {'FPz' 'Cz'}));
assert(isequal({c.labels}, {'FPz' 'Cz'}));
c = eeg_checkchanlocs(struct('labels', {3 'Cz'}));
assert(isequal({c.labels}, {'E3' 'Cz'}));

if ismatlab
  c = eeg_checkchanlocs(struct('labels', {string('FPz') string('Cz')}));
  assert(isequal({c.labels}, {'FPz' 'Cz'}));
  c = eeg_checkchanlocs(struct('labels', {3 string('Cz')}));
  assert(isequal({c.labels}, {'E3' 'Cz'}));
  c = eeg_checkchanlocs(struct('labels', {string('') string(missing)}));
  assert(isequal({c.labels}, {'E1' 'E2'}));

  labels = {EEG.chanlocs.labels};
  for k = 1:EEG.nbchan
    EEG.chanlocs(k).labels = string(labels{k});
  end
  EEG.setname = string('my set');
  EEG = eeg_checkset(EEG);
  assert(all(cellfun(@ischar, {EEG.chanlocs.labels})));
  assert(isequal({EEG.chanlocs.labels}, labels));
  assert(ischar(EEG.setname) && strcmp(EEG.setname, 'my set'));

  EEG.setname = string(missing);
  EEG = eeg_checkset(EEG);
  assert(isequal(EEG.setname, ''));
end
