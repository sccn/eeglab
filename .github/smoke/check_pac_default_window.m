% The default window and times of pac follow the frames, not the trials (#1424).
X = EEGep.data(1,:,:);
Y = EEGep.data(2,:,:);
tlim = {'tlimits', [EEGep.xmin EEGep.xmax]*1000};
opt = {'freqs', [20 40], 'freqs2', 10, 'wavelet', 8, 'wavelet2', 3, 'padratio', 1, 'freqscale', 'log'};
winsize = max(pow2(nextpow2(EEGep.pnts)-3), 4);

% Same grid for 20, 40 and 80 trials, equal to the one of the window given by hand.
for n = [20 40 80]
  [p, times, freqs] = pac(X(1,:,1:n), Y(1,:,1:n), EEGep.srate, tlim{:}, opt{:});
  [pw, timesw, freqsw] = pac(X(1,:,1:n), Y(1,:,1:n), EEGep.srate, tlim{:}, opt{:}, 'winsize', winsize);
  assert(numel(freqs) == 11 && numel(times) == 127, 'pac grid is %d x %d for %d trials', numel(freqs), numel(times), n);
  assert(isequal(p, pw) && isequal(times, timesw) && isequal(freqs, freqsw));
end

% Data given as (times, trials) and as one trial in a column.
[p, times, freqs] = pac(X(1,:,1:20), Y(1,:,1:20), EEGep.srate, tlim{:}, opt{:});
[p2, times2, freqs2] = pac(squeeze(X(1,:,1:20)), squeeze(Y(1,:,1:20)), EEGep.srate, tlim{:}, opt{:});
assert(isequal(p, p2) && isequal(times, times2) && isequal(freqs, freqs2));
[p1, times1, freqs1] = pac(X(1,:,1)', Y(1,:,1)', EEGep.srate, tlim{:}, opt{:});
assert(isequal(times, times1) && isequal(freqs, freqs1));

% Without tlimits, the times run from 0 to the length of the epoch, in ms.
[p, times] = pac(X(1,:,1:20), Y(1,:,1:20), EEGep.srate, opt{:});
[pt, timest] = pac(X(1,:,1:20), Y(1,:,1:20), EEGep.srate, opt{:}, 'tlimits', [0 EEGep.pnts/EEGep.srate*1000]);
assert(isequal(p, pt) && isequal(times, timest));

% A wavelet call that gives nfreqs and timesout keeps its values (develop d527fc4a0).
p = pac(X(1,:,1:20), Y(1,:,1:20), EEGep.srate, tlim{:}, opt{:}, 'nfreqs', 4, 'timesout', -200:50:1000);
assert(isequal(size(p), [4 1 25]));
assert(abs(sum(abs(p(:))) - 3046.177657) < 1e-6 * 3046.177657);
