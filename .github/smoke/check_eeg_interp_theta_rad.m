EEGa = pop_select(EEG, 'point', [1 10]);
EEGb = EEGa;
EEGb.chanlocs(5).theta = EEGb.chanlocs(5).theta + 360;
EEGa = eeg_interp(EEGa, 13, 'invdist');
EEGb = eeg_interp(EEGb, 13, 'invdist');
assert(max(abs(double(EEGa.data(13,:)) - double(EEGb.data(13,:)))) < 1e-3);
