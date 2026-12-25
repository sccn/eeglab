% Keeping one epoch makes the data continuous: xmin, xmax and times must agree
OUT = pop_select(EEGep, 'trial', 1);
assert(OUT.trials == 1);
assert(OUT.xmin == 0);
assert(OUT.xmax == (OUT.pnts-1)/OUT.srate);
assert(isequal(OUT.times, linspace(0, OUT.xmax*1000, OUT.pnts)));
assert(isequal(OUT.data, EEGep.data(:, :, 1)));
% A baseline given in ms is relative to the event for one kept epoch
BASE = pop_rmbase(OUT, [0 500]);
ref = bsxfun(@minus, double(OUT.data), mean(double(OUT.data(:, 129:193)), 2));
assert(max(abs(double(BASE.data(:)) - ref(:))) < 1e-3);
% Epoched and continuous datasets keep their time axis
TWO = pop_select(EEGep, 'trial', 1:2);
assert(TWO.xmin == EEGep.xmin && isequal(TWO.times, EEGep.times));
CONT = eeg_checkset(EEG);
assert(CONT.xmin == 0 && isequal(CONT.times, EEG.times));
