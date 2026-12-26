% Identical conditions have neither an effect nor an error variance (#1322).
savedRng = rng;
cleanupRng = onCleanup(@() rng(savedRng));
X = double(EEGep.data(1:8, 1:64, 1:11));
opt = {'paired', 'on', 'structoutput', 'on', 'verbose', 'off'};
for method = {'param', 'perm'}
  args = [opt {'method', method{1}, 'naccu', 73}];
  rng(613, 'twister');
  one = statcond({X, X, X}, args{:});
  rng(613, 'twister');
  two = statcond(repmat({X}, 2, 3), args{:});
  assert(isequal(one.df, [2 20]) && isequal(two.df, {[1 10], [2 20], [2 20]}));
  stats = [{one.stat} two.stat];
  pvals = [{one.pval} two.pval];
  for k = 1:4
    assert(isequal(size(stats{k}), [8 64]) && all(isnan(stats{k}(:))));
    assert(isequal(size(pvals{k}), [8 64]) && all(isnan(pvals{k}(:))));
  end
  if strcmp(method{1}, 'perm')
    draws = [{one.surrog} two.surrog];
    for k = 1:4
      assert(isequal(size(draws{k}), [8 64 73]) && all(isnan(draws{k}(:))));
    end
  end
end
slow = statcond({X, X, X}, opt{:}, 'method', 'perm', 'naccu', 3, 'arraycomp', 'off');
assert(all(isnan(slow.surrog(:))) && all(isnan(slow.pval(:))));

% A paired bootstrap can make all three conditions identical in just one draw.
D = {X(:,:,1:3), X(:,:,4:6), X(:,:,7:9)};
if exist('OCTAVE_VERSION', 'builtin')
  draw = anova1rm_cell(repmat(D(1), 1, 3)); % different random stream
else
  boot = {'paired', 'on', 'method', 'bootstrap', 'naccu', 1001, 'verbose', 'off'};
  rng(424, 'twister');
  S = statcond(D, boot{:}, 'structoutput', 'on');
  rng(424, 'twister');
  R = statcond(D, boot{:}, 'returnresamplingarray', 'on');
  assert(isequal(R{1}(:,889,:), R{2}(:,889,:), R{3}(:,889,:)));
  assert(all(isfinite(S.stat(:))));
  draw = S.surrog(:,:,889);
end
assert(isequal(size(draw), [8 64]) && all(isnan(draw(:))));

% Duplicating a row leaves the column effect intact.
param = [opt {'method', 'param'}];
one = statcond(D, param{:});
two = statcond([D; D], param{:});
for k = [1 3]
  assert(all(isnan(two.stat{k}(:))) && all(isnan(two.pval{k}(:))));
end
assert(all(isfinite(one.stat(:))) && isequal(one.df, two.df{2}));
assert(all(abs(two.stat{2}(:) - one.stat(:)) < 1e-12));
assert(all(abs(two.pval{2}(:) - one.pval(:)) < 1e-12));

% At three adjacent points the F ratios are 0/0, 0/positive and positive/0.
A = repmat(1:11, 3, 1);
B = A + [zeros(1,11); 1 -1 zeros(1,9); ones(1,11)];
mix = statcond({A, B, A}, param{:});
assert(isequaln(mix.stat, [NaN; 0; Inf]) && isequaln(mix.pval, [NaN; 1; 0]));
duplicated = statcond({A, B, A; A, B, A}, param{:});
assert(isequaln(duplicated.stat{2}, mix.stat) && isequaln(duplicated.pval{2}, mix.pval));
cluster = [opt {'method', 'perm', 'naccu', 19, 'cluster', 'on', 'alpha', .05}];
regular = statcond({A, B, A}, cluster{:});
forced = statcond({A, B}, cluster{:}, 'forceanova', 'on');
for result = {regular, forced}
  assert(isnan(result{1}.pval(1)) && result{1}.pval(2) == 1);
  assert(~any(result{1}.mask(1:2)));
end

% Reference from fitrm and ranova, in order: one factor, rows, columns, interaction.
G = {[1 2 4 3 5], [2 2 3 5 4], [3 4 2 5 6];
     [2 3 1 4 5], [4 2 5 3 6], [5 6 3 7 4]};
refF = [21/16, 162/47, 684/229, 84/229];
refP = [0.321398757198788, 0.136945123345787, 0.107424159414063, 0.704014971136000];
offset = cellfun(@(v) v + (1:5)*2^30, G, 'UniformOutput', false);
tiny = cellfun(@(v) v * 2^(-40), G, 'UniformOutput', false);
for grid = {G, offset, tiny}
  one = statcond(grid{1}(1,:), param{:});
  two = statcond(grid{1}, param{:});
  assert(isequal(one.df, [2 8]) && isequal(two.df, {[1 4], [2 8], [2 8]}));
  assert(all(abs([one.stat two.stat{:}] - refF) < 1e-12));
  assert(all(abs([one.pval two.pval{:}] - refP) < 1e-12));
end
