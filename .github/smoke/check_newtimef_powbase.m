% powbase for each 'trialbase' mode, as described in the help of newtimef.
dat = double(EEGep.data(1,:,:));
args = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, [3 0.5], ...
  'plotersp', 'off', 'plotitc', 'off', 'verbose', 'off'};

% 'off': mean baseline power, 10*log10 for 'scale', 'log'
[~, ~, powbase, times, ~, ~, ~, tfdata] = newtimef(dat, args{:});
power = abs(tfdata).^2;
base = times < 0;
basepower = mean(mean(power(:,base,:), 3), 2)';
assert(max(abs(powbase - 10*log10(basepower))) < 1e-9);
[~, ~, powbase] = newtimef(dat, args{:}, 'scale', 'abs');
assert(max(abs(powbase - basepower) ./ basepower) < 1e-9);

% 'on': 1 at every frequency on both scales, 0 for 'basenorm', 'on'
[~, ~, powbase] = newtimef(dat, args{:}, 'trialbase', 'on');
assert(max(abs(powbase - 1)) < 1e-9);
[~, ~, powbase] = newtimef(dat, args{:}, 'trialbase', 'on', 'scale', 'abs');
assert(max(abs(powbase - 1)) < 1e-9);
[~, ~, powbase] = newtimef(dat, args{:}, 'trialbase', 'on', 'basenorm', 'on');
assert(max(abs(powbase)) < 1e-9);

% 'full': mean over trials of baseline power over whole-trial power,
% 10*log10 for 'scale', 'log' with a baseline
ratio = mean(mean(power(:,base,:), 2) ./ mean(power, 2), 3)';
[~, ~, powbase] = newtimef(dat, args{:}, 'trialbase', 'full');
assert(max(abs(powbase - 10*log10(ratio))) < 1e-9);
assert(abs(ratio(5) - 1.06363874297) < 1e-6);
[~, ~, powbase] = newtimef(dat, args{:}, 'trialbase', 'full', 'scale', 'abs');
assert(max(abs(powbase - ratio)) < 1e-9);
[~, ~, powbase] = newtimef(dat, args{:}, 'trialbase', 'full', 'baseline', NaN);
assert(max(abs(powbase - 1)) < 1e-9);

% two conditions: one cell per condition, NaN without a baseline
dat2 = double(EEGep.data(2,:,:));
[~, ~, powbase] = newtimef({dat dat2}, args{:});
[~, ~, powbase2] = newtimef(dat2, args{:});
common = (10*log10(basepower) + powbase2)/2;
assert(iscell(powbase) && numel(powbase) == 2);
assert(max(abs(powbase{1} - common)) < 1e-9 && isequal(powbase{1}, powbase{2}));
[~, ~, powbase] = newtimef({dat dat2}, args{:}, 'baseline', NaN);
assert(isequaln(powbase, {NaN NaN}));
