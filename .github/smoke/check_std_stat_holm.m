% Verify Holm step-down multiple-comparison correction in std_stat.
n = 20;
z = (1:n) - mean(1:n);
z = z/std(z);
tval = @(p) sqrt((n-1)*(1./betaincinv(p, (n-1)/2, 0.5) - 1));
args = {'condstats', 'on', 'paired', {'on' 'off'}};

cases = {
  [.03; .04],                 [.06; .06],                 [0; 0]
  [.04; .03],                 [.06; .06],                 [0; 0]
  [.04999; .04999],           [.09998; .09998],           [0; 0]
  [.04; .01; .03],            [.06; .03; .06],            [0; 1; 0]
  [.5; .9; .7],               [1; 1; 1],                  [0; 0; 0]
  [.03; NaN; .01],            [.06; NaN; .03],            [0; 0; 1]
  [.04 .01 .03; .2 .005 .6],  [.12 .05 .12; .4 .03 .6],   []
};

for k = 1:size(cases, 1)
  p = cases{k,1};
  expectedP = cases{k,2};
  expectedMask = cases{k,3};

  pSafe = p;
  nanMask = isnan(p);
  pSafe(nanMask) = 0.5;
  if any(nanMask(:))
    d = sqrt((n-1)/n * (pSafe.^(-1/(n-1)) - 1));
    c1 = repmat(z, size(p, 1), 1) + repmat(d, 1, n);
    c2 = -c1;
    c3 = zeros(size(c1));
    c1(nanMask,:) = 0;
    c2(nanMask,:) = 0;
    data = {c1; c2; c3};
  else
    if size(p, 2) > 1
      x = bsxfun(@plus, reshape(z, 1, 1, n), tval(pSafe)/sqrt(n));
    else
      x = bsxfun(@plus, z, tval(pSafe)/sqrt(n));
    end
    data = {x; zeros(size(x))};
  end

  raw = std_stat(data, args{:}, 'mcorrect', 'none');
  assert(isequal(size(raw{1}), size(p)));
  assert(isequal(isnan(raw{1}), nanMask));
  assert(all(abs(raw{1}(~nanMask) - p(~nanMask)) < 1e-10));

  h = std_stat(data, args{:}, 'mcorrect', 'holms');
  if size(p, 2) > 1
    assert(isequal(size(h{1}), [2 3]));
  end
  assert(isequal(size(h{1}), size(expectedP)));
  assert(isequal(isnan(h{1}), isnan(expectedP)));
  assert(all(abs(h{1}(~isnan(expectedP)) - expectedP(~isnan(expectedP))) < 1e-10));

  if ~isempty(expectedMask)
    m = std_stat(data, args{:}, 'mcorrect', 'holms', 'alpha', 0.05);
    assert(isequal(m{1}, expectedMask));
  end
end

% Check monotonicity and [0, 1] cap on recorded epoched EEG data.
if ~exist('EEGep', 'var')
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end
half = floor(EEGep.trials / 2);
epA = double(squeeze(mean(EEGep.data(:, 150:200, 1:half), 2)));
epB = double(squeeze(mean(EEGep.data(:, 150:200, half+1:2*half), 2)));
rawEp = std_stat({epA; epB}, args{:}, 'mcorrect', 'none');
holmEp = std_stat({epA; epB}, args{:}, 'mcorrect', 'holms');
maskEp = std_stat({epA; epB}, args{:}, 'mcorrect', 'holms', 'alpha', 0.05);
[~, ord] = sort(rawEp{1}(:));
assert(all(diff(holmEp{1}(ord)) >= -1e-12));
assert(all(holmEp{1}(:) >= 0 & holmEp{1}(:) <= 1));
assert(isequal(maskEp{1}, double(holmEp{1} < 0.05)));
