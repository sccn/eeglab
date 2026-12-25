% Exact counts, for vector and matrix observations
d = [1 2 3 4; 5 6 7 8];
obs = [5; 6];
assert(max(abs(stat_surrogate_pvals(d, obs, 'one')   - [1; 4]/5)) < 1e-12);
assert(max(abs(stat_surrogate_pvals(d, obs, 'right') - [1; 4]/5)) < 1e-12);
assert(max(abs(stat_surrogate_pvals(d, obs, 'left')  - [5; 3]/5)) < 1e-12);
assert(max(abs(stat_surrogate_pvals(d, obs, 'both')  - [2/5; 1])) < 1e-12);
assert(abs(stat_surrogate_pvals((1:4)', 5, 'one') - 1/5) < 1e-12);
assert(isequal(size(stat_surrogate_pvals(rand(3, 4, 10), rand(3, 4), 'both')), [3 4]));

% Rounded ties count, infinite and undefined statistics
assert(stat_surrogate_pvals(single([pi 0 0 0]), pi+1e-6, 'one') == 2/5);
assert(stat_surrogate_pvals([Inf 0 0 0], Inf, 'one') == 2/5);
assert(isnan(stat_surrogate_pvals([1 2 3 4], NaN, 'both')));

% Five pairs have 32 sign flips, so an exact two-sided p is at least 2/32
if ~exist('OCTAVE_VERSION', 'builtin')
  savedRng = rng;
  restoreRng = onCleanup(@() rng(savedRng));
end
rand('seed', 1); randn('seed', 1);
a = randn(200, 5) + 2;
b = randn(200, 5);
[~, ~, p] = statcond({a b}, 'paired', 'on', 'method', 'perm', 'naccu', 2000, 'verbose', 'off');
assert(min(p(:)) > 0.03);

% 256 tests cannot pass Bonferroni with 2000 permutations, even with a real effect
a = randn(256, 16) + 5;
b = randn(256, 16);
b(1,:) = a(1,:); % undefined statistic
opts = {'condstats', 'on', 'paired', {'on' 'off'}, 'method', 'perm', 'naccu', 2000, 'alpha', 0.05};
mask = std_stat({a; b}, opts{:}, 'mcorrect', 'bonferoni');
assert(~any(mask{1}(:)));
mask = std_stat({a; b}, opts{:}, 'mcorrect', 'none');
assert(~mask{1}(1) && all(mask{1}(2:end)));
if ~exist('OCTAVE_VERSION', 'builtin')
  clear restoreRng;
  assert(isequal(rng, savedRng));
  clear savedRng;
end
