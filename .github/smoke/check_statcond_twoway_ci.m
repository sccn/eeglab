data = cell(2, 3);
for i = 1:2
  for j = 1:3
    x = sin((1:4)' * (1:12) * (i + 2*j) + i);
    data{i, j} = x - mean(x, 2) + 2*(i - 1);
  end
end

methods = {'perm', 'bootstrap'};
pairings = {'on', 'off'};
for m = 1:numel(methods)
  for p = 1:numel(pairings)
    r = statcond(data, 'method', methods{m}, 'paired', pairings{p}, ...
      'naccu', 200, 'structoutput', 'on', 'alpha', 0.05, 'verbose', 'off');
    assert(iscell(r.ci) && numel(r.ci) == 3);
    assert(iscell(r.mask) && numel(r.mask) == 3);
    for k = 1:3
      assert(isequal(r.mask{k}, r.pval{k} < 0.05));
      assert(isequal(r.ci{k}, stat_surrogate_ci(r.surrog{k}, 0.05, 'one')));
      assert(isequal(size(r.mask{k}), [4 1]));
      assert(isequal(size(r.ci{k}), [2 4]));
    end
  end
end
