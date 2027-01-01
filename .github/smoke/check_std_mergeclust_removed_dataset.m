ALLEEG = [EEGep EEGep EEGep];
ALLEEG(2).icaweights = ALLEEG(2).icaweights * 1.01;
ALLEEG(3).icaweights = ALLEEG(3).icaweights * 1.02;
[STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'clust', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'} {'index' 3 'subject' 'S03'}});
STUDY = std_createclust(STUDY, ALLEEG, 'clusterind', mod(0:95, 4), 'algorithm', {'manual'});

merged = std_mergeclust(STUDY, ALLEEG, [3 4]);
expected = sort([2:4:32 3:4:32]);
assert(isequal(merged.cluster(end).sets, kron(1:3, ones(1, 16))));
assert(isequal(merged.cluster(end).comps, repmat(expected, 1, 3)));
for c = [3 4]
  assert(strcmp(merged.cluster(c).child{end}, merged.cluster(end).name));
end

% Check both deletion and an empty slot at each position.
cases = {};
for k = 1:3
  S = STUDY;
  A = ALLEEG;
  S.datasetinfo(k) = [];
  A(k) = [];
  cases(end+1, :) = {S, A};
  cases(end+1, :) = {STUDY, pop_delset(ALLEEG, k)};
end
cases(end+1, :) = {STUDY, ALLEEG(2:3)};

% The parent still references dataset 3 after the selected clusters lose it.
S = STUDY;
for c = 1:length(S.cluster)
  drop = S.cluster(c).sets(1,:) == 3;
  S.cluster(c).sets(:, drop) = [];
  S.cluster(c).comps(drop) = [];
end
shifted = STUDY;
shifted.cluster([3 4]) = S.cluster([3 4]);
shifted.datasetinfo(1) = [];
cases(end+1, :) = {shifted, ALLEEG(2:3)};

% An unused empty slot and NaN padding are both allowed.
A = pop_delset(ALLEEG, 3);
merged = std_mergeclust(S, A, [3 4]);
assert(isequal(merged.cluster(end).sets, kron(1:2, ones(1, 16))));
S.cluster(3).sets(2,:) = NaN;
S.cluster(4).sets(2,:) = NaN;
merged = std_mergeclust(S, A, [3 4]);
assert(all(isnan(merged.cluster(end).sets(2,:))));
S.cluster(3).sets(2,1) = 3;
cases(end+1, :) = {S, A};

[S, A] = std_substudy(STUDY, ALLEEG, 'dataset', [2 3]);
merged = std_mergeclust(S, A, [3 4]);
assert(isequal(merged.cluster(end).sets, kron(1:2, ones(1, 16))));
assert(isequal(merged.cluster(end).comps, repmat(expected, 1, 2)));

message = ['std_mergeclust: cannot merge clusters because some of their datasets were removed ' ...
  'from the STUDY. Run std_checkset to reset the clusters, then cluster again.'];
for k = 1:size(cases, 1)
  caught = '';
  try
    std_mergeclust(cases{k, 1}, cases{k, 2}, [3 4]);
  catch err
    caught = err.message;
  end
  assert(strcmp(caught, message), 'Unexpected result for removal case %d: %s', k, caught);
end
