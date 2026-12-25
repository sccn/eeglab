% On the abs scale, both conditions use the arithmetic mean of baseline powers.
x = double(squeeze(EEGep.data(1,:,:)));
y = double(squeeze(EEGep.data(2,:,:)));
a = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, [3 0.5], ...
  'plotersp', 'off', 'plotitc', 'off', 'verbose', 'off'};
[e, ~, p, t, ~, ~, ~, tf] = newtimef({x y}, a{:}, 'scale', 'abs');
pow1 = mean(abs(tf{1}).^2, 3);
pow2 = mean(abs(tf{2}).^2, 3);
common = (mean(pow1(:, t < 0), 2) + mean(pow2(:, t < 0), 2))/2;
expected = {pow1 ./ common, pow2 ./ common};
[scaled, ~, scaledBase] = newtimef({10*x 10*y}, a{:}, 'scale', 'abs');
for k = 1:2
  assert(all(abs(e{k}(:) ./ expected{k}(:) - 1) < 1e-9));
  assert(all(e{k}(:) > 0));
  assert(all(abs(p{k} ./ common' - 1) < 1e-9));
  assert(all(abs(scaled{k}(:) ./ e{k}(:) - 1) < 1e-9));
  assert(all(abs(scaledBase{k} ./ (100*p{k}) - 1) < 1e-9));
end
assert(isequal(e{3}, e{1} - e{2}));

% Pin both transforms and the unchanged log and separate baseline results.
fftArgs = a;
fftArgs{4} = 0;
[ef, ~, pf] = newtimef({x y}, fftArgs{:}, 'scale', 'abs', 'winsize', 64);
[el, ~, pl] = newtimef({x y}, a{:}, 'scale', 'log');
[eo, ~, po] = newtimef({x y}, a{:}, 'scale', 'abs', 'commonbase', 'off');
sample = @(ersp, base) [ersp{1}(5,10) ersp{2}(5,10) base{1}(5) base{2}(5)];
actual = [sample(e, p); sample(ef, pf); sample(el, pl); sample(eo, po)];
reference = [1.84508579162  0.568799642954 754.943791876 754.943791876
             3.36948094284  0.840893830743 178.502634981 178.502634981
             3.20542782272 -1.90514467133   28.2338840038 28.2338840038
             1.25411134418  1.07570260123 1110.69568928  399.191894469];
assert(all(abs(actual(:) ./ reference(:) - 1) < 1e-6));

% Repeat the same permutations for each comparison in MATLAB.
if ~exist('OCTAVE_VERSION', 'builtin')
  xs = x(:,1:30);
  ys = y(:,1:30);
  args = [a {'timesout', 60, 'alpha', 0.05}];
  rng(1);
  [~, ~, singleBase, ~, ~, singleBoot] = newtimef(xs, args{:}, 'scale', 'abs');
  rng(1);
  [~, itc, base, ~, ~, boot, itcBoot] = newtimef({xs ys}, args{:}, 'scale', 'abs');
  limits = singleBoot .* (singleBase ./ base{1})';
  assert(all(abs(boot{1}(:) ./ limits(:) - 1) < 1e-9));
  assert(all(boot{1}(:) > 0) && all(boot{2}(:) > 0));

  rng(1);
  [~, logItc, ~, ~, ~, logBoot, logItcBoot] = newtimef({xs ys}, args{:}, 'scale', 'log');
  assert(all(abs(boot{3}(:) - logBoot{3}(:)) < 1e-9));
  assert(all(abs(itc{3}(:) - logItc{3}(:)) < 1e-9));
  assert(all(abs(itcBoot{3}(:) - logItcBoot{3}(:)) < 1e-9));

  rng(1);
  [~, bigItc, ~, ~, ~, bigBoot, bigItcBoot] = newtimef({1000*xs 1000*ys}, args{:}, 'scale', 'abs');
  assert(all(isfinite(bigBoot{3}(:))) && all(isfinite(bigItc{3}(:))) && all(isfinite(bigItcBoot{3}(:))));
  assert(all(abs(bigBoot{3}(:) - boot{3}(:)) < 1e-9));
end
