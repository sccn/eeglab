% Channel 1 of the epoched sample data. Reference values from develop (5059b8571).
x = double(squeeze(EEGep.data(1,:,:)));
opts = {'plotersp', 'off', 'plotitc', 'off', 'verbose', 'off'};
% cycles, extra options, [ersp(5,10) powbase(5)] for 'off' and 'on'
cases = {
  [3 0.5], {},              [0.983360963157 30.4559508633 -0.00670295559438 1]
  0,       {'winsize', 64}, [3.56897959244  24.2230967655  0.101070845318   1]
};
for k = 1:size(cases, 1)
  extra = cases{k, 2};
  args = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, cases{k, 1}, ...
    opts{:}, extra{:}};
  [e0, ~, p0] = newtimef(x, args{:}, 'trialbase', 'off');
  [e1, ~, p1] = newtimef(x, args{:}, 'trialbase', 'on');
  actual = [e0(5,10) p0(5) e1(5,10) p1(5)];
  expected = cases{k, 3};
  assert(all(abs(actual - expected) <= 1e-6 * abs(expected)));

  % Correct each full trial, then use the baseline of the trial average.
  args = [args {'trialbase', 'full'}];
  [e, ~, p, t, ~, ~, ~, tf] = newtimef(x, args{:});
  power = abs(tf).^2;
  avg = mean(power ./ mean(power, 2), 3);
  base = mean(avg(:,t < 0), 2);
  expected = 10*log10(avg ./ base);
  assert(max(abs(e(:) - expected(:))) < 1e-9);
  assert(max(abs(p(:) - 10*log10(base))) < 1e-9);
  assert(max(abs(e(:) - e1(:))) > 1);
  reused = newtimef(x, args{:}, 'powbase', p);
  assert(max(abs(reused(:) - e(:))) < 1e-9);

  [z, ~, pz] = newtimef(x, args{:}, 'basenorm', 'on');
  avg = mean((power - mean(power, 2)) ./ std(power, [], 2), 3);
  base = avg(:,t < 0);
  expected = (avg - mean(base, 2)) ./ std(base, [], 2);
  assert(max(abs(z(:) - expected(:))) < 1e-9);
  assert(max(abs(pz(:) - mean(base, 2))) < 1e-9);
end

% Trial gains must cancel in both conditions and in their permutation limits.
if ~exist('OCTAVE_VERSION', 'builtin')
  y = double(squeeze(EEGep.data(2,:,:)));
  data = {x(:,1:30), y(:,31:70)};
  args = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, [3 0.5], ...
    opts{:}, 'timesout', 60, 'alpha', 0.05, 'trialbase', 'full'};
  rng(1);
  scaled = {data{1} .* (0.5 + 19.5*rand(1, 30)), data{2} .* (0.5 + 19.5*rand(1, 40))};
  rng(1);
  [e, ~, ~, ~, ~, limits] = newtimef(data, args{:});
  rng(1);
  [es, ~, ~, ~, ~, scaledLimits] = newtimef(scaled, args{:});
  for k = 1:3
    assert(max(abs(e{k}(:) - es{k}(:))) < 1e-9);
    assert(max(abs(limits{k}(:) - scaledLimits{k}(:))) < 1e-9);
  end
end
