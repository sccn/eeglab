% Verify unpaired 1-way and 2-way ANOVA in statcond for unequal and equal group sizes.
if ~exist('EEGep', 'var')
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end
tol = 1e-9;

% 1. One factor with three unequal groups across all three rotations.
g = {single(1:7), single(1:12), single(1:17)};
refF1 = 3.77986470926885;
refP1 = 0.0332591923051041;
for k = 1:3
  [F, df, p] = statcond(g, 'paired', 'off', 'verbose', 'off');
  assert(isequal(df, [2 33]));
  assert(abs(F - refF1) <= tol * abs(refF1));
  assert(abs(p - refP1) <= tol * abs(refP1));
  g = g([2 3 1]);
end

% 2. Two independent factors across all three column rotations and a row swap.
C0 = {single(1:6),  single(1:8),  single(1:11); ...
      single(1:13), single(1:12), single(1:10)};
refF2 = [3.63965613215129, 0.108241252550884, 1.80493631942544];
refP2 = [0.0617420323677914, 0.897605277562519, 0.174266860500352];
refDf2 = {[1 54], [2 54], [2 54]};
cases = {C0, C0(:, [2 3 1]), C0(:, [3 1 2]), C0([2 1], :)};
for k = 1:numel(cases)
  [f, df, p] = statcond(cases{k}, 'paired', 'off', 'verbose', 'off');
  for e = 1:3
    assert(isequal(df{e}, refDf2{e}));
    assert(abs(f{e} - refF2(e)) <= tol * abs(refF2(e)));
    assert(abs(p{e} - refP2(e)) <= tol * abs(refP2(e)));
  end
end

% 3. Multi-dimensional arrays (channels x time x trials) match point-by-point calls.
sub = EEGep.data(1:3, 10:13, :);
arr1 = {sub(:, :, 1:7), sub(:, :, 8:19), sub(:, :, 20:36)};
[Farr1, ~, Parr1] = statcond(arr1, 'paired', 'off', 'verbose', 'off');
arr2 = {sub(:, :, 1:5),  sub(:, :, 6:12),  sub(:, :, 13:21); ...
        sub(:, :, 22:27), sub(:, :, 28:35), sub(:, :, 36:45)};
[Farr2, ~, Parr2] = statcond(arr2, 'paired', 'off', 'verbose', 'off');
for ch = 1:size(sub, 1)
  for pt = 1:size(sub, 2)
    pt1 = cell(1, 3);
    for c = 1:3
      pt1{c} = reshape(arr1{c}(ch, pt, :), 1, []);
    end
    [f1, ~, p1] = statcond(pt1, 'paired', 'off', 'verbose', 'off');
    assert(abs(Farr1(ch, pt) - f1) <= tol * max(1, abs(f1)));
    assert(abs(Parr1(ch, pt) - p1) <= tol * max(1, abs(p1)));

    pt2 = cell(2, 3);
    for r = 1:2
      for c = 1:3
        pt2{r, c} = reshape(arr2{r, c}(ch, pt, :), 1, []);
      end
    end
    [f2, ~, p2] = statcond(pt2, 'paired', 'off', 'verbose', 'off');
    for e = 1:3
      assert(abs(Farr2{e}(ch, pt) - f2{e}) <= tol * max(1, abs(f2{e})));
      assert(abs(Parr2{e}(ch, pt) - p2{e}) <= tol * max(1, abs(p2{e})));
    end
  end
end

% 4. Single observation in a cell under permutation testing across rotations.
g1 = {3, 1:12, 1:17};
for k = 1:3
  [F, df, p] = statcond(g1, 'paired', 'off', 'method', 'perm', 'naccu', 2000, 'verbose', 'off');
  assert(isequal(df, [2 27]));
  assert(abs(F - 1.6612) < 1e-3);
  assert(p > 0.12 && p < 0.30);
  g1 = g1([2 3 1]);
end

% 5. Equal cells match the closed-form balanced 1-way and 2-way ANOVA formulas.
nc = 10;
eq = cell(2, 3);
M = zeros(4, 5, 2, 3);
SSE = zeros(4, 5);
idx = 0;
for r = 1:2
  for c = 1:3
    blk = double(EEGep.data(1:4, 20:24, idx + (1:nc)));
    idx = idx + nc;
    eq{r, c} = blk;
    cm = mean(blk, 3);
    M(:, :, r, c) = cm;
    SSE = SSE + sum(bsxfun(@minus, blk, cm).^2, 3);
  end
end
Mr = mean(M, 4);
Mc = mean(M, 3);
Mg = mean(Mr, 3);
SSR = 3 * nc * sum(bsxfun(@minus, Mr, Mg).^2, 3);
SSC = 2 * nc * sum(bsxfun(@minus, Mc, Mg).^2, 4);
SSI = nc * sum(sum(bsxfun(@plus, bsxfun(@minus, bsxfun(@minus, M, Mr), Mc), Mg).^2, 4), 3);
MSE = SSE / (2 * 3 * (nc - 1));
refEq2 = {SSR ./ MSE, (SSC / 2) ./ MSE, (SSI / 2) ./ MSE};
[Feq2, dfeq2] = statcond(eq, 'paired', 'off', 'verbose', 'off');
assert(isequal(dfeq2, {[1 54], [2 54], [2 54]}));
for e = 1:3
  assert(all(abs(Feq2{e}(:) - refEq2{e}(:)) <= tol * max(1, abs(refEq2{e}(:)))));
end

M1 = squeeze(M(:, :, 1, :));
SSE1 = zeros(4, 5);
for c = 1:3
  SSE1 = SSE1 + sum(bsxfun(@minus, eq{1, c}, mean(eq{1, c}, 3)).^2, 3);
end
SSC1 = nc * sum(bsxfun(@minus, M1, mean(M1, 3)).^2, 3);
refEq1 = (SSC1 / 2) ./ (SSE1 / (3 * (nc - 1)));
[Feq1, dfeq1] = statcond(eq(1, :), 'paired', 'off', 'verbose', 'off');
assert(isequal(dfeq1, [2 27]));
assert(all(abs(Feq1(:) - refEq1(:)) <= tol * max(1, abs(refEq1(:)))));

% 6. Empty cell yields NaN without throwing an error or warning.
lastwarn('');
[Femp1, ~, Pemp1] = statcond({zeros(4, 5, 0), eq{1, 2}, eq{1, 3}}, 'paired', 'off', 'verbose', 'off');
assert(isempty(strfind(lower(lastwarn), 'singular')));
assert(all(isnan(Femp1(:))) && all(isnan(Pemp1(:))));
empty2 = eq;
empty2{2, 2} = zeros(4, 5, 0);
lastwarn('');
[Femp2, ~, Pemp2] = statcond(empty2, 'paired', 'off', 'verbose', 'off');
assert(isempty(strfind(lower(lastwarn), 'singular')));
for e = 1:3
  assert(all(isnan(Femp2{e}(:))) && all(isnan(Pemp2{e}(:))));
end

% 7. F values do not depend on how many rows are computed together (blocks of surrogates).
rows = double(reshape(EEGep.data(1:4, 101:115, :), 60, []));
sizes = {[8 11 9], [8 6 9; 7 8 5]};
for k = 1:2
  last = cumsum(sizes{k}(:));
  cells = cell(size(sizes{k}));
  for c = 1:numel(cells)
    cells{c} = rows(:, last(c)-sizes{k}(c)+1:last(c));
  end
  Fall = cell(1, 3);
  [Fall{:}] = anova2_cell(cells);
  for nrow = [2 7 30]
    for first = 1:nrow:60
      part = first:min(first+nrow-1, 60);
      Fpart = cell(1, 3);
      [Fpart{:}] = anova2_cell(cellfun(@(x) x(part, :), cells, 'UniformOutput', false));
      for e = 1:3
        assert(isequaln(Fpart{e}, Fall{e}(part, :)), 'F differs with %d rows at once', nrow);
      end
    end
  end
end

% 8. Points without variance are never significant, whatever the order of the groups.
const = [1; 0.1; 1e5/3]; % 0.1 and 1e5/3 have no exact mean in double precision
rows = [double(reshape(EEGep.data(1:3, 120, :), 3, [])); repmat(const, 1, EEGep.trials)];
sizes = {[7 12 17], [12 17 7], [17 7 12], [6 8 11; 13 12 10], [8 11 6; 12 10 13], [5 5 5; 5 5 6], ...
         [5 5 5], [5 5 5; 5 5 5]};
opt = {'paired', 'off', 'alpha', 0.05, 'structoutput', 'on', 'verbose', 'off'};
for k = 1:numel(sizes)
  last = cumsum(sizes{k}(:));
  cells = cell(size(sizes{k}));
  for c = 1:numel(cells)
    cells{c} = rows(:, last(c)-sizes{k}(c)+1:last(c));
  end
  res = statcond(cells, opt{:});
  alone = statcond(cellfun(@(x) x(1:3, :), cells, 'UniformOutput', false), opt{:});
  if ~iscell(res.stat)
    res.stat = {res.stat}; res.pval = {res.pval}; res.mask = {res.mask}; alone.stat = {alone.stat};
  end
  for e = 1:numel(res.stat)
    assert(all(isnan(res.stat{e}(4:6))) && all(isnan(res.pval{e}(4:6))), 'Constant point has an F value');
    assert(~any(res.mask{e}(4:6)), 'Constant point is significant');
    assert(isequal(res.stat{e}(1:3), alone.stat{e}), 'Constant points change the other points');
  end
end
% Balanced groups can have rounding errors in both the cell and grand means.
args = {'paired', 'off', 'verbose', 'off'};
for n = [5 7 39]
  for value = [0.1 0.1i]
    g = repmat({value*ones(1, n)}, 1, 3);
    [F, df, p] = statcond(g, args{:});
    assert(isnan(F) && isnan(p) && isequal(df, [2 3*(n-1)]));
  end
  g = repmat({0.1*ones(1, n)}, 1, 3);
  for method = {'perm', 'bootstrap'}
    [F, ~, p] = statcond(g, args{:}, 'method', method{1}, 'naccu', 40);
    assert(isnan(F) && isnan(p));
  end
end
values = [(1:100)/10 100000/3]';
for n = 5:40
  [F, ~, p] = statcond(repmat({repmat(values, 1, n)}, 1, 3), args{:});
  assert(all(isnan(F)) && all(isnan(p)), 'Constant point has a result for n = %d', n);
end
[F, ~, p] = statcond({1:5, 2:6, 3:7}, args{:});
assert(abs(F - 2) < tol && abs(p - 0.177978515625) < tol);
[F, ~, p] = statcond({ones(1, 5), 2*ones(1, 5), 3*ones(1, 5)}, args{:});
assert(F == Inf && p == 0);
F = statcond({1+eps*[0 4], 1+eps*[8 12], 1+eps*[16 20]}, args{:});
assert(abs(F - 16) < tol);
% no variance within the cells, only the rows or only the columns differ: no other effect
opt = {'paired', 'off', 'alpha', 0.05, 'structoutput', 'on', 'verbose', 'off'};
sizes = {[12 12; 5 3], [5 3; 12 12], [4 7 5; 9 6 3; 2 8 10]};
vals = [0.1 0 0.3; 0 0.1 0.7; 0.1 0.2 0.3; 1 2 3]; % points x levels
for k = 1:numel(sizes)
  for effect = 1:2 % 1 rows, 2 columns
    cells = cell(size(sizes{k}));
    first = 1;
    for c = 1:numel(cells)
      sub = cell(1, 2);
      [sub{:}] = ind2sub(size(cells), c);
      trials = first:first+sizes{k}(c)-1;
      first = trials(end)+1;
      cells{c} = [repmat(vals(:, sub{effect}), 1, numel(trials)); double(reshape(EEGep.data(1, 120, trials), 1, []))];
    end
    res = statcond(cells, opt{:});
    for e = 1:3
      assert(isequal(res.mask{e}(1:4), repmat(e == effect, 4, 1)), 'Wrong effect for cells without variance');
    end
    alone = statcond(cellfun(@(x) x(5, :), cells, 'UniformOutput', false), opt{:});
    assert(isequal(cellfun(@(x) x(5), res.stat), [alone.stat{:}]), 'Constant points change the other points');
  end
end
% same cell means in each row, in another order: no row effect, also when the data vary by rounding errors only
for dev = [0 5e-17]
  cells = {zeros(1,6), 0.1*ones(1,8), 0.4*ones(1,11); 0.1*ones(1,13), 0.4*ones(1,12), zeros(1,10)};
  cells{1}(2:3) = [dev -dev];
  for k = 1:2
    res = statcond(cells, opt{:});
    assert(isequal([res.mask{:}], [false true true]), 'Row effect found where the row means are equal');
    res = statcond(cells', opt{:});
    assert(isequal([res.mask{:}], [true false true]), 'Column effect found where the column means are equal');
    cells = cells(:, end:-1:1);
  end
end
% data that vary by a few rounding units: same F as for the integers behind them, in every order
g1 = {[-6 6], [0 12 0 12], [6 18 6 18 6 18]};
g2 = {[-18 18], [-6 30 -6 30], [6 42 6 42 6 42]};
near = @(g) cellfun(@(x) 1+eps*x, g, 'UniformOutput', false);
orders = perms(1:3);
for k = 1:size(orders, 1)
  res = statcond(near(g1(orders(k, :))), opt{:});
  assert(abs(res.stat - 2.5) < tol && ~res.mask, 'Wrong F for nearly constant data');
  res = statcond(cellfun(@(x) 1i*x, near(g1(orders(k, :))), 'UniformOutput', false), opt{:});
  assert(abs(res.stat - 2.5) < tol && ~res.mask, 'Wrong F for nearly constant complex data');
  g = g2([1 1], orders(k, :));
  res = statcond(near(g), opt{:});
  ref = statcond(g, opt{:});
  for e = 1:3
    assert(abs(res.stat{e} - ref.stat{e}) < tol && ~res.mask{e}, 'Wrong F for nearly constant data');
  end
  assert(abs(res.pval{2} - 0.137238) < 1e-6);
end
% rows with equal means and a tiny level: no row effect in any order, with or without variance
g3 = {.1*ones(1,6) .4*ones(1,8) 1e-17*ones(1,11); .4*ones(1,13) 1e-17*ones(1,12) .1*ones(1,10)};
g4 = g3;
g4{2,2}(2:3) = 1e-17+[-1 1]*eps(1e-17);
for k = 1:size(orders, 1)
  res = statcond(g3(:, orders(k, :)), opt{:});
  assert(~any(res.mask{1}) && ~(res.pval{1} < 0.05), 'Rounding makes a row effect');
  res = statcond(g4(:, orders(k, :)), opt{:});
  assert(res.stat{1} == 0 && res.pval{1} == 1 && res.mask{2} && res.mask{3}, 'Rounding makes a row effect');
end
% complex data: same F as for the integers behind the magnitudes, in every order of the observations
g5 = {[-2 2], [2 6 2 6], [-2 2 -2 2 -2 2]};
for phase = [1+1i, 3-4i, 1i]
  g = cellfun(@(x) phase*(1+eps*x), g5, 'UniformOutput', false);
  for k = 1:2
    res = statcond(g, opt{:});
    assert(abs(res.stat - 4) < tol && ~res.mask, 'Wrong F for nearly constant complex data');
    g = cellfun(@fliplr, g, 'UniformOutput', false);
  end
end
res = statcond({0.1i*ones(1,3), 0.1i*ones(1,5), 0.1i*ones(1,7)}, opt{:});
assert(isnan(res.stat) && ~res.mask, 'Constant complex data are significant');
