% FieldTrip permutation t tests must return two-sided p values that match the mask (issue 1170).
if exist('ft_freqstatistics', 'file')
  d = [-16.54836 -20.13734 10.91346 -24.72913 5.80250 -12.48197 -9.11029 -14.77506];
  X = [d; -d];
  opts = {'condstats','on','paired',{'on','off'},'mode','fieldtrip', ...
    'fieldtripmethod','montecarlo','fieldtripnaccu','all'};
  p = std_stat({X; zeros(size(X))}, opts{:});
  mask = std_stat({X; zeros(size(X))}, opts{:}, 'fieldtripalpha', .05);
  signs = 2*(dec2bin(0:255,8)-'0')-1;
  obs = abs(sum(X,2));
  strict = mean(abs(X*signs') > obs+1e-9, 2);  % 0.0625, ties not counted
  ties   = mean(abs(X*signs') > obs-1e-9, 2);  % 0.0703125, ties counted
  assert(all(p{1}(:) >= strict-1e-12 & p{1}(:) <= ties+1e-12));
  assert(~any(mask{1}(:)));

  t = linspace(0, 2, 200)';
  A = sin((1:200)'*(1:8)*1.7) + repmat(t, 1, 8);
  B = cos((1:200)'*(1:8)*2.3);
  for paired = {'on', 'off'}
    F = statcondfieldtrip({A B}, 'method', 'montecarlo', 'naccu', 500, ...
      'paired', paired{1}, 'alpha', .05, 'structoutput', 'on');
    assert(isequal(logical(F.mask), F.pval <= .05));
    assert(any(F.pval(:) > .6));  % one-tailed values stay near or below 0.5
  end
else
  disp('FieldTrip not found, skipping check_statcondfieldtrip_twotailed');
end
