% Separate fiducials and ignored locations on the first call.
labels = {'Cz' 'Nz'};
[ref, refInfo, refEdit] = eeg_checkchanlocs(struct('labels', labels, 'type', {'EEG' 'FID'}));
for types = {{'EEG' 'FID'}, {"EEG" "FID"}, {'EEG' "FID"}, {"EEG" "fid"}, {"EEG" "IGNORE"}}
  [c, info, editChans] = eeg_checkchanlocs(struct('labels', labels, 'type', types{1}));
  assert(isequal({c.labels}, {'Cz'}));
  assert(isequal({info.nodatchans.labels}, {'Nz'}));
  assert(ischar(c.type) && ischar(info.nodatchans.type));
  assert(isequal({editChans.labels}, labels) && isequal([editChans.datachan], [1 0]));
  if strcmp(types{1}{2}, 'FID')
    assert(isequal(c, ref) && isequal(info, refInfo) && isequal(editChans, refEdit));
  end
end

ordinary = {{"EEG" "EOG"}, {'EEG' []}, {'EEG' 5}};
if ismatlab
  ordinary{end+1} = {"EEG" string(missing)};
  ordinary{end+1} = {"EEG" ["FID" "IGNORE"]};
end
for types = ordinary
  [c, info] = eeg_checkchanlocs(struct('labels', labels, 'type', types{1}));
  assert(isequal({c.labels}, labels) && isempty(info.nodatchans));
end

% The extra location has no corresponding row in the recording.
assert(EEG.nbchan == 32);
for fidType = {'FID', "FID"}
  dataset = EEG;
  dataset.chanlocs(33).labels = 'Nz';
  dataset.chanlocs(33).type = fidType{1};
  dataset = eeg_checkset(dataset);
  assert(isequal({dataset.chanlocs.labels}, {EEG.chanlocs.labels}));
  assert(isequal({dataset.chaninfo.nodatchans.labels}, {'Nz'}));
  assert(isequal(dataset.data, EEG.data) && isequal(dataset.history, EEG.history));
end
