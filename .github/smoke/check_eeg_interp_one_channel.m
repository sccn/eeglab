EEGone = eeg_interp(EEG, 3);
assert(isequal(size(EEGone.data), size(EEG.data)));
assert(isequal(EEGone.data([1 2 4:32],:), EEG.data([1 2 4:32],:)));
r = corrcoef(double(EEGone.data(3,:)), double(EEG.data(3,:)));
assert(r(1,2) > 0.9);

% With only FPz as a located source, every located target must follow FPz.
targets = [3:5 7:32];
for addNaN = [false true]
  source = EEGep;
  if addNaN
    source.data(1, 10, 2) = NaN;
    source = eeg_checkset(source);
  end
  out = eeg_interp(source, {source.chanlocs(2:end).labels}, 'spherical');
  assert(isequal(size(out.data), size(source.data)));
  assert(strcmp(class(out.data), class(source.data)));
  assert(isequal({out.chanlocs.labels}, {source.chanlocs.labels}));
  assert(isequaln(out.data([1 2 6], :, :), source.data([1 2 6], :, :)));
  assert(isequaln(out.data(targets, :, :), repmat(source.data(1, :, :), [numel(targets) 1 1])));
end
