cuts = [320 420];
for k = 1:2
  E = eeg_emptyset; E.srate = 100; E.nbchan = 1; E.pnts = 1000; E.xmin = 0; E.data = sin((1:1000).^2/(300*k));
  E.event = struct('type', 'boundary', 'latency', cuts(k)+0.5, 'duration', 50);
  E.filename = sprintf('d%d.set', k); E.filepath = tempdir; E = eeg_checkset(E);
  if k == 1, S = E; else, S(2) = E; end
end
[tmp, bnd] = eeg_getdatact(S);
assert(isequal(bnd, [320 1000 1420]));
% MATLAB only: Octave detrend rejects the 3D epoch array that std_spec passes it (std_spec.m line 442).
if ~exist('OCTAVE_VERSION', 'builtin')
  W = [];
  for k = 1:2, for s = 1:50:901, if ~any([cuts(k) 1000] >= s & [cuts(k) 1000] <= s+99), W = cat(3, W, S(k).data(:, s:s+99)); end; end; end
  R = eeg_emptyset; R.srate = 100; R.nbchan = 1; R.pnts = 100; R.trials = size(W, 3); R.xmin = 0; R.data = W; R.filename = 'r.set'; R.filepath = tempdir; R = eeg_checkset(R);
  opt = {'channels', {'a'}, 'specmode', 'fft', 'savefile', 'off', 'recompute', 'on'};
  X = std_spec(S, opt{:}, 'trialinfo', struct('cond', {1 2}));
  Xref = std_spec(R, opt{:});
  assert(isequal(size(X), size(Xref)) && max(abs(double(X(:)) - double(Xref(:)))) < 1e-4);
end
