trial2 = eeg_getdatact(EEGep, 'trialindices', 2, 'reshape', '2d');
assert(isequal(size(trial2), [32 384]));
assert(isequal(trial2, EEGep.data(:,:,2)));
assert(isequal(eeg_getdatact(EEGep, 'trialindices', 2), EEGep.data(:,:,2)));
assert(isequal(eeg_getdatact(EEGep, 'trialindices', 1, 'reshape', '2d'), EEGep.data(:,:,1)));

pair = eeg_getdatact(EEGep, 'trialindices', [3 2], 'reshape', '2d');
assert(isequal(pair, [EEGep.data(:,:,3) EEGep.data(:,:,2)]));
assert(isequal(eeg_getdatact(EEGep), EEGep.data));
assert(isequal(eeg_getdatact(EEGep, 'reshape', '2d'), EEGep.data(:,:)));
samples = eeg_getdatact(EEGep, 'reshape', '2d', 'samples', [1 385]);
assert(isequal(samples, [EEGep.data(:,1,1) EEGep.data(:,1,2)]));
samples = eeg_getdatact(EEGep, 'trialindices', [3 2], 'reshape', '2d', 'samples', [1 385]);
assert(isequal(samples, [EEGep.data(:,1,3) EEGep.data(:,1,2)]));
