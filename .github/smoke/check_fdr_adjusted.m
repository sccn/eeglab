% BH adjusted p-values, compared with known values and with the direct mask.
tol = 1e-12;
assert(max(abs(fdr([0.024995 0.20]) - [0.04999 0.20])) < tol);
assert(max(abs(fdr([0.02476 0.20]) - [0.04952 0.20])) < tol);  % inside (0.04951, 0.05) old grid drop
assert(max(abs(fdr([0.04 0.01 0.03 0.02]) - 0.04)) < tol);  % monotonicity and order
assert(max(abs(fdr([0.6 0.9]) - [0.9 0.9])) < tol);         % no upper limit at 0.1
assert(max(abs(fdr([1e-9 0.5]) - [2e-9 0.5])) < 1e-15);    % no lower limit at 1e-6
assert(isequal(fdr(0.3), 0.3) && isempty(fdr([])));
assert(max(abs(fdr([0.01 NaN 0.04]) - [0.03 1 0.06])) < tol);

pvals = reshape(mod((1:210)*0.6180339887, 1).^3, [7 10 3]);
adjusted = fdr(pvals);
assert(isequal(size(adjusted), size(pvals)));
for q = [0.001 0.01 0.05 0.1 0.2]
  [~, direct] = fdr(pvals, q);
  assert(isequal(adjusted < q, direct), 'Masks differ at q = %g', q);
end

% Paired t-tests with raw p-values close to 0.024995 and 0.20 (19 df).
x = (1:20) - 10.5;
x = [x; x]/std(x) + repmat([2.433535933197; 1.327728209027]/sqrt(20), 1, 20);
data = {x; zeros(size(x))};
args = {'condstats', 'on', 'paired', {'on' 'off'}};
raw      = std_stat(data, args{:});
adjusted = std_stat(data, args{:}, 'mcorrect', 'fdr');
mask     = std_stat(data, args{:}, 'mcorrect', 'fdr', 'alpha', 0.05);
[~, direct] = fdr(raw{1}, 0.05);
assert(max(abs(raw{1}(:) - [0.024995; 0.20])) < 1e-8);
assert(max(abs(adjusted{1}(:) - [0.04999; 0.20])) < 1e-7);
assert(isequal(mask{1}(:), [1; 0]) && isequal(logical(mask{1}(:)), direct(:)));

% A p-value of 0 (permutation statistics) stays 0 and remains finite on plots.
assert(isequal(fdr([0 0.5]), [0 0.5]));
if exist('OCTAVE_VERSION', 'builtin') && isempty(available_graphics_toolkits())
  return
end
pzero = [zeros(5, 1); 0.5*ones(EEGep.pnts - 5, 1)];
erp = {mean(EEGep.data(1, :, 1:40), 3)'*[1 1.1 0.9 1]; mean(EEGep.data(1, :, 41:80), 3)'*[1 1.1 0.9 1]};
std_plotcurve(EEGep.times, erp, 'condstats', {pzero});
found = false;
for h = findobj(gcf, 'type', 'line')'
  y = get(h, 'ydata');
  assert(all(isfinite(y)));
  found = found || (numel(y) == EEGep.pnts && all(y(1:5) == 6));
end
assert(found);
close(gcf);
