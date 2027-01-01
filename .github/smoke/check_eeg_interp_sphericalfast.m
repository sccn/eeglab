% The 'sphericalfast' method of eeg_interp has default parameters and keeps its fast path.
bad = [3 17];
good = setdiff(1:EEGep.nbchan, bad);
EEGref = eeg_interp(EEGep, bad, 'spherical');
tol = 1e-5 * max(abs(double(EEGref.data(:))));

EEGfast = eeg_interp(EEGep, bad, 'sphericalfast');
assert(isa(EEGfast.data, 'double'));
assert(isequal(size(EEGfast.data), size(EEGep.data)));
assert(EEGfast.nbchan == EEGep.nbchan);
assert(max(abs(double(EEGfast.data(:)) - double(EEGref.data(:)))) <= tol);
assert(isequal(EEGfast.data(good,:), double(EEGep.data(good,:))));
assert(~isequal(EEGfast.data(bad,:), double(EEGep.data(bad,:))));
assert(isequal(EEGfast.icaweights, EEGep.icaweights)); % pop_select is skipped
assert(~isequal(EEGref.icaweights, EEGep.icaweights));

EEGpar = eeg_interp(EEGep, bad, 'sphericalfast', [], [0 4 7]);
assert(isequal(EEGpar.data, EEGfast.data));
assert(isequal(EEGpar.icaweights, EEGep.icaweights));

params = [1e-5 3 20];
EEGpar = eeg_interp(EEGep, bad, 'sphericalfast', [], params);
EEGref2 = eeg_interp(EEGep, bad, 'spherical', [], params);
assert(max(abs(double(EEGpar.data(:)) - double(EEGref2.data(:)))) <= tol);
assert(max(abs(EEGpar.data(:) - EEGfast.data(:))) > tol);

EEGrm = pop_select(EEGep, 'nochannel', bad);
EEGfs = eeg_interp(EEGrm, EEGep.chanlocs, 'sphericalfast');
assert(max(abs(double(EEGfs.data(:)) - double(EEGref.data(:)))) <= tol);
