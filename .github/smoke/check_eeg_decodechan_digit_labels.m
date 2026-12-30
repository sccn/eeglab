% Missing digit labels must never remove channels by position.
assert(EEG.nbchan == 32);
for request = {{'1'}, {'2'}, {'1', '2'}}
  selected = pop_select(EEG, 'rmchannel', request{1});
  assert(selected.nbchan == 32);
  assert(isequal(selected.data, EEG.data));
end

lab = EEG.chanlocs(3).labels;
removed = pop_select(EEG, 'rmchannel', {lab, '1'});
kept = pop_select(EEG, 'channel', {lab, '1'});
assert(isequal(removed.data, EEG.data([1 2 4:32], :)));
assert(isequal(kept.data, EEG.data(3, :)));

for request = {{'1'}, {'1', '2'}}
  missing = false;
  try
    eeg_decodechan(EEG.chanlocs, request{1});
  catch err
    missing = ~isempty(strfind(err.message, 'not found'));
  end
  assert(missing);
end

numbered = EEG;
for i = 1:32
  numbered.chanlocs(i).labels = num2str(33-i);
end
numbered = eeg_checkset(numbered);
removed = pop_select(numbered, 'rmchannel', {'5'});
assert(isequal(removed.data, EEG.data([1:27 29:32], :)));

for request = {[1 2], '1 2', '[1 2]'}
  assert(isequal(eeg_decodechan(EEG.chanlocs, request{1}), [1 2]));
end
