% Rows are conditions (slot 1), columns are groups (slot 2).
n = 12;
npts = 3;
base = cell(2, 3);
for i = 1:2
  for j = 1:3
    k = i + 2*(j-1);
    samples = sin((1:npts)'*(1:n)*k + k);
    % Remove incidental marginal differences before adding the known effect.
    base{i,j} = samples - mean(samples, 2);
  end
end

modes = {'eeglab'};
if exist('ft_freqstatistics', 'file')
  modes{end+1} = 'fieldtrip';
else
  disp('Skipping FieldTrip main effects (ft_freqstatistics unavailable)');
end
pairings = {{'on' 'on'}, {'on' 'off'}, {'off' 'on'}, {'off' 'off'}};
passed = true(numel(modes), numel(pairings));
for m = 1:numel(modes)
  for p = 1:numel(pairings)
    paired = pairings{p};
    args = {'mode', modes{m}, 'condstats', 'on', 'groupstats', 'on', 'paired', paired};
    for e = 1:2
      % Shift only the second level of variable e.
      data = base(:,1:2);
      o = 3-e;
      if e == 1
        data{2,1} = data{2,1} + 3;
      else
        data{1,2} = data{1,2} + 3;
      end
      data{2,2} = data{2,2} + 3;

      [pcond, pgroup, pinter, ~, ~, statsinter] = std_stat(data, args{:});
      marginal = {pcond, pgroup};
      for j = 1:2
        assert(all(marginal{e}{j}(:) < 0.001));
        assert(all(marginal{o}{j}(:) > 0.05));
      end
      correct = all(pinter{e}(:) < 0.001) && all(pinter{o}(:) > 0.05) && ...
        min(abs(statsinter{e}(:))) > max(abs(statsinter{o}(:)));
      passed(m,p) = passed(m,p) && correct;

      % Do not threshold the random null p-values in permutation mode.
      if strcmp(modes{m}, 'eeglab')
        [~, ~, pinter, ~, ~, statsinter] = std_stat(data, args{:}, 'method', 'perm', 'naccu', 200);
        permCorrect = all(pinter{e}(:) < 0.05) && ...
          min(abs(statsinter{e}(:))) > max(abs(statsinter{o}(:)));
        passed(m,p) = passed(m,p) && permCorrect;
      end
    end
    fprintf('%s %s/%s both main effects correct: %d\n', modes{m}, paired{:}, passed(m,p));
  end
end
assert(all(passed(:)), 'Incorrect main effect order');

% Unequal level counts distinguish the two numerator degrees of freedom.
for paired = {'on', 'off'}
  [~, df] = statcond(base, 'paired', paired{1}, 'verbose', 'off');
  assert(df{1}(1) == 1 && df{2}(1) == 2);
end
