% Longest run in 99 surrogates: 2 in 10, 1 in 40, 0 in 49.
S = zeros(4, 99);
S(1:2, 1:10) = 10;
S(3, 11:50) = 10;
data = {zeros(4, 17), zeros(4, 17)};
opt = {'paired', 'on', 'method', 'perm', 'naccu', 99, 'surrog', S, 'alpha', .05, ...
  'cluster', 'on', 'structoutput', 'on', 'verbose', 'off'};

cases = {
  [0; 10; 0; 0],       [1; 0.51; 1; 1],       [false; false; false; false]
  [10; 10; 0; 0],      [0.11; 0.11; 1; 1],    [false; false; false; false]
  [10; 10; 10; 0],     [0.01; 0.01; 0.01; 1], [true; true; true; false]
  [0; 0; 0; NaN],      [1; 1; 1; 1],          [false; false; false; false]
  [0; 0; 2.13; -2.11], [1; 1; 0.51; 1],       [false; false; false; false]
};

for k = 1:size(cases, 1)
  r = statcond(data, opt{:}, 'stats', cases{k, 1});
  assert(isequal(size(r.pval), [4 1]), 'Unexpected pval size in case %d', k);
  assert(max(abs(r.pval - cases{k, 2})) < 1e-12, 'Unexpected pval in case %d', k);
  assert(islogical(r.mask) && isequal(r.mask, cases{k, 3}), 'Unexpected mask in case %d', k);
end

% Unpaired 1 way ANOVA: critical F(2, 24) is 3.403.
dataAnova = {zeros(4, 9), zeros(4, 9), zeros(4, 9)};
rAnova = statcond(dataAnova, 'paired', 'off', 'method', 'perm', 'naccu', 99, ...
  'surrog', S, 'stats', [0; 3.5; 0; 3.3], 'alpha', .05, ...
  'cluster', 'on', 'structoutput', 'on', 'verbose', 'off');
assert(max(abs(rAnova.pval - [1; 0.51; 1; 1])) < 1e-12, 'Unexpected ANOVA pval');
assert(islogical(rAnova.mask) && isequal(rAnova.mask, false(4, 1)), 'Unexpected ANOVA mask');
