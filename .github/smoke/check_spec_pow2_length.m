% A full-length window used to leave timef with no window positions.
repaired = [128 128; 128 64; 256 256; 512 512; 1024 1024];
% Sampling rate, points, sum and peak power on develop (5059b8571).
unchanged = [
  128   100   0.0535623478997172   0.0145062207392848
  128   256   0.013286592245995    0.0071417041708893
  250   250   0.0265778465431849   0.0070099996839757
  500   500   0.0132369865757431   0.00347819114434938
  1000  1000  0.00660551589736935  0.00173240566508881
];
cases = [repaired; unchanged(:, 1:2)];
for k = 1:size(cases, 1)
  sr = cases(k, 1);
  n = cases(k, 2);
  t = (0:n-1)/sr;
  x = sin(2*pi*10*t) + 0.5*cos(2*pi*23*t);
  w = min(sr, n);
  [p, f] = spec(x, w, sr, w, 0);
  assert(all(isfinite(p)), 'Nonfinite power at %d Hz, %d points', sr, n);
  [peak, imax] = max(p);
  if k <= size(repaired, 1)
    assert(isequal(size(p), [w/2 1]));
    assert(numel(f) == numel(p));
    assert(abs(f(imax) - 10) <= f(2) - f(1));
  else
    expected = unchanged(k - size(repaired, 1), 3:4);
    assert(all(abs([sum(p) peak] - expected) < 1e-9 * expected));
  end

  if sr == 128 && n == 128
    peak128 = peak;
    output = evalc('pOverlap = spec(x, 128, 128, 128, 64);');
    assert(all(isfinite(pOverlap)) && isempty(output));
  elseif sr == 128 && n == 100
    % Both estimates use a 64-point window.
    assert(abs(peak128 - peak) < 0.05 * peak);
  end
end
