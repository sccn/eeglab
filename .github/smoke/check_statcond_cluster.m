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

% Replay the returned statistics and surrogates without specifying naccu.
if ~exist('EEGep', 'var')
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end
epochs = double(EEGep.data(1:4, 101:105, 1:48));
groups = mat2cell(epochs, 4, 5, [12 12 12 12]);
groups = reshape(groups, 1, 4);
if exist('OCTAVE_VERSION', 'builtin')
  rand('state', 3);
  randn('state', 3);
else
  savedRng = rng;
  restoreRng = onCleanup(@() rng(savedRng));
  rng(3, 'twister');
end
a = randn(4, 5, 12);
b = randn(4, 5, 12);
b(:, 2:3, :) = b(:, 2:3, :) + 1.5;
oneDim = {reshape(a(:, 1, :), 4, 12), reshape(b(:, 1, :), 4, 12)};
tests = {
  {a, b},                'on',  'both'
  oneDim,                'on',  'both'
  {a, b},                'off', 'both'
  groups(1:3),           'on',  'one'
  reshape(groups, 2, 2), 'on',  'one'
};
for k = 1:size(tests, 1)
  [data, cluster, tail] = tests{k, :};
  opt = {'method', 'perm', 'cluster', cluster, 'alpha', .05, 'paired', 'on', ...
    'structoutput', 'on', 'verbose', 'off', 'tail', tail};
  r = statcond(data, opt{:}, 'naccu', 199);
  replay = statcond(data, opt{:}, 'surrog', r.surrog, 'stats', r.stat);
  assert(isempty(replay.df));
  for field = {'pval', 'mask', 'ci', 'surrog', 'stat'}
    assert(isequal(replay.(field{1}), r.(field{1})), 'Different %s in case %d', field{1}, k);
  end
  if k == 1
    assert(any(r.pval(:) < 1));
    flat = reshape(r.surrog, 20, 199);
    replay = statcond(data, opt{:}, 'surrog', flat, 'stats', r.stat(:), 'naccu', 200);
    assert(isequal(replay.pval, r.pval) && isequal(replay.surrog, r.surrog));
    bad = flat';
  elseif iscell(r.surrog)
    bad = r.surrog;
    bad{2} = reshape(bad{2}, 20, 199)';
  else
    continue;
  end

  % A transposed surrogate must not be silently reshaped.
  rejected = false;
  try
    statcond(data, opt{:}, 'surrog', bad, 'stats', r.stat);
  catch err
    rejected = strcmp(err.identifier, 'statcond:surrogSize');
  end
  assert(rejected, 'Expected a surrogate size error in case %d', k);
end
