EEGone = eeg_interp(EEG, 3);
assert(isequal(size(EEGone.data), size(EEG.data)));
assert(isequal(EEGone.data([1 2 4:32],:), EEG.data([1 2 4:32],:)));
r = corrcoef(double(EEGone.data(3,:)), double(EEG.data(3,:)));
assert(r(1,2) > 0.9);
