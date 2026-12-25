% With 'outputformat', 'old', powbase is linear power (issue 1118).
dat = double(EEGep.data(1,:,:));
args = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, [3 0.5], ...
  'plotersp', 'off', 'plotitc', 'off', 'verbose', 'off'};

% No dB conversion of powbase in these calls: both formats return the same.
same = {
  {'baseline', NaN}
  {'baseline', NaN, 'scale', 'abs'}
  {'baseline', NaN, 'trialbase', 'full'}
  {'trialbase', 'on'}
  {'scale', 'abs'}
};
for k = 1:size(same, 1)
  extra = same{k};
  [ersp, itc, powbase] = newtimef(dat, args{:}, extra{:});
  [erspold, itcold, powbaseold] = newtimef(dat, args{:}, extra{:}, 'outputformat', 'old');
  assert(isequal(powbaseold, powbase), 'Unexpected old powbase in case %d', k);
  assert(isequal(erspold, ersp));
  assert(isequal(itcold, abs(itc)));
end
[~, ~, powbaseold] = newtimef(dat, args{:}, 'baseline', NaN, 'outputformat', 'old');
assert(abs(powbaseold(5) - 1011.47858365) <= 1e-6 * 1011.47858365);

% With a baseline and the log scale, the old format converts dB to linear.
% Reference value from develop (5059b8571).
converted = {
  {}
  {'trialbase', 'full'}
};
for k = 1:size(converted, 1)
  extra = converted{k};
  [ersp, itc, powbase] = newtimef(dat, args{:}, extra{:});
  [erspold, itcold, powbaseold] = newtimef(dat, args{:}, extra{:}, 'outputformat', 'old');
  assert(max(abs(powbaseold - 10.^(powbase/10)) ./ powbaseold) < 1e-12, ...
    'Unexpected converted powbase in case %d', k);
  assert(isequal(erspold, ersp));
  assert(isequal(itcold, abs(itc)));
  if k == 1, assert(abs(powbaseold(5) - 1110.69568928) <= 1e-6 * 1110.69568928); end
end
