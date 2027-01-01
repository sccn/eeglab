% Supplied draws determine the p values even with the default method.
S = zeros(4, 99);
S(1:2, 1:10) = 10;
S(3, 11:50) = 10;
data = {zeros(4, 17), zeros(4, 17)};
stats = [0; 10; 20; -5];
opt = {'surrog', S, 'stats', stats, 'verbose', 'off'};
[t, df, p, draws] = statcond(data, opt{:});
assert(isequal(size(p), [4 1]) && isa(p, 'double'));
assert(max(abs(p - [1; .22; .02; .02])) < 1e-12);
assert(isempty(df) && isequal(t, stats) && isequal(draws, S));
[tp, dfp, pp, drawsp] = statcond(data, opt{:}, 'method', 'perm');
assert(isequal({t, df, p, draws}, {tp, dfp, pp, drawsp}));

opt = [opt {'structoutput', 'on'}];
one = statcond(data, opt{:}, 'tail', 'one');
assert(max(abs(one.pval - [1; .11; .01; 1])) < 1e-12);
cluster = statcond(data, opt{:}, 'cluster', 'on');
assert(isequal(cluster.pval, p) && ~isfield(cluster, 'mask'));

r = statcond(data, opt{:}, 'alpha', .05);
perm = statcond(data, opt{:}, 'alpha', .05, 'method', 'perm');
assert(strcmp(r.method, 'param') && isequal(r.pval, p));
assert(islogical(r.mask) && isequal(r.mask, [false; false; true; true]));
assert(isequal(r.ci, [0 0 0 0; 10 10 10 0]));
for field = {'pval', 'mask', 'ci', 'surrog', 'stat'}
  assert(isequal(r.(field{1}), perm.(field{1})), 'Different %s', field{1});
end

% Replay all three F tests with the same draws from the recorded epochs.
if ~exist('EEGep', 'var')
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end
epochs = double(EEGep.data(1:4, 101:105, 1:48));
groups = reshape(mat2cell(epochs, 4, 5, [12 12 12 12]), 2, 2);
opt = {'structoutput', 'on', 'verbose', 'off'};
r = statcond(groups, opt{:}, 'method', 'perm', 'naccu', 99);
replay = statcond(groups, opt{:}, 'surrog', r.surrog, 'stats', r.stat, 'tail', 'one');
assert(isequal(replay.pval, r.pval));

% Empty draws leave the parametric test unchanged.
x = (1:4)' * (1:10);
data2 = {sin(x), cos(x) + 2};
r = statcond(data2, opt{:});
empty = statcond(data2, opt{:}, 'surrog', [], 'stats', []);
assert(isempty(r.surrog) && isequal(r, empty));
