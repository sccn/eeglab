% Reference values from develop (249180d47) on the epoched sample data.
dat = double(EEGep.data(1,:,:));
opts = {'plotersp', 'off', 'plotitc', 'off', 'verbose', 'off'};
% cycles, extra options, [ersp(5,10) powbase(5) abs(tfdata(5,10,1))]
cases = {
  0,       {'winsize', 64, 'baseline', NaN},                 [27.7920763579 218.055237456 4.00065173228]
  0,       {'winsize', 64, 'baseline', NaN, 'scale', 'abs'}, [601.461226815 218.055237456 4.00065173228]
  [3 0.5], {'baseline', NaN},                                [31.4393118265 1011.47858365 19.4774435783]
  [3 0.5], {'baseline', NaN, 'scale', 'abs'},                [1392.93606386 1011.47858365 19.4774435783]
  0,       {'winsize', 64},                                  [3.56897959244 24.2230967655 4.00065173228]
  [3 0.5], {},                                               [0.983360963157 30.4559508633 19.4774435783]
};
for k = 1:size(cases, 1)
  extra = cases{k, 2};
  [ersp, ~, powbase, ~, ~, ~, ~, tfdata] = newtimef(dat, EEGep.pnts, ...
    [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, cases{k, 1}, opts{:}, extra{:});
  actual = [ersp(5,10) powbase(5) abs(tfdata(5,10,1))];
  expected = cases{k, 3};
  assert(all(abs(actual - expected) <= 1e-6 * abs(expected)), ...
    'Unexpected newtimef values in case %d', k);
  if any(strcmp(extra, 'abs'))
    power = mean(abs(tfdata).^2, 3);
    assert(max(abs(ersp(:) - power(:))) < 1e-9 * max(ersp(:)));
  end
end

% Linear ERSP has a mean of 1 at each frequency during the baseline.
[ersp, ~, ~, times] = newtimef(dat, EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, ...
  EEGep.srate, [3 0.5], opts{:}, 'scale', 'abs', 'baseline', 0, ...
  'trialbase', 'off', 'basenorm', 'off');
assert(any(times < 0));
assert(all(abs(mean(ersp(:, times < 0), 2) - 1) < 1e-9));

% STUDY defaults to log power when no scale was saved.
assert(strcmp(newtimefpowerunit(struct('baseline', NaN, 'basenorm', 'on')), '10*log10(\muV^{2})'));
params = struct('scale', 'log', 'baseline', NaN, 'basenorm', 'off');
assert(strcmp(newtimefpowerunit(params), '10*log10(\muV^{2})'));
params.scale = 'abs';
assert(strcmp(newtimefpowerunit(params), '\muV^{2}'));
params.baseline = 0;
assert(strcmp(newtimefpowerunit(params), 'ratio to baseline'));
params.scale = 'log';
assert(strcmp(newtimefpowerunit(params), 'dB'));

% Without a baseline, multiplying the signal by 10 scales only raw power.
% trialbase, basenorm, scale, label, expected ERSP factor
normalization = {
  'on',   'off', 'log', 'dB',            1
  'full', 'off', 'log', 'dB',            1
  'on',   'off', 'abs', 'ratio to baseline', 1
  'full', 'off', 'abs', 'ratio to baseline', 1
  'off',  'on',  'abs', '\muV^{2}',    100
  'on',   'on',  'abs', 'std.',          1
  'full', 'on',  'abs', 'std.',          1
};
for k = 1:size(normalization, 1)
  extra = {'baseline', NaN, 'trialbase', normalization{k, 1}, ...
    'basenorm', normalization{k, 2}, 'scale', normalization{k, 3}};
  args = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, 0, ...
    'winsize', 64, opts{:}, extra{:}};
  ersp = newtimef(dat, args{:});
  scaled = newtimef(10*dat, args{:});
  expected = normalization{k, 5} * ersp;
  assert(max(abs(scaled(:) - expected(:))) < 1e-9 * max(abs(expected(:))));
  assert(strcmp(newtimefpowerunit(struct(extra{:})), normalization{k, 4}), ...
    'Unexpected power unit in normalization case %d', k);
end
