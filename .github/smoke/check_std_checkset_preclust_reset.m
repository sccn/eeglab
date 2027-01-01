ALLEEG = [EEGep EEGep EEGep];
ALLEEG(2).icaweights = ALLEEG(2).icaweights * 1.01;
ALLEEG(3).icaweights = ALLEEG(3).icaweights * 1.02;
[STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'clust', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'} {'index' 3 'subject' 'S03'}});
for k = 1:3
  STUDY.datasetinfo(k).comps = 1:32;
end
STUDY.etc.preclust.clustlevel = 1;
STUDY.etc.preclust.preclustparams = {};
STUDY.etc.preclust.preclustdata = reshape(1:192, 96, 2);

% A consistency check alone must keep valid preclustering.
checked = std_checkset(STUDY, ALLEEG);
assert(isequaln(checked.cluster, STUDY.cluster));
assert(isequaln(checked.etc.preclust, STUDY.etc.preclust));

% Removing any dataset invalidates the rows for the old parent cluster.
for k = 1:3
  S = STUDY;
  A = ALLEEG;
  A(k) = [];
  S.datasetinfo(k) = [];
  out = evalc('[S, A] = std_checkset(S, A);');
  assert(~isempty(strfind(out, 'clusters have been reinitialized')));
  assert(numel(S.cluster(1).comps) == 64);
  assert(isequaln(S.etc, rmfield(STUDY.etc, 'preclust')));
  msg = '';
  try
    pop_clust(S, A, 'algorithm', 'kmeanscluster', 'clus_num', 2);
  catch err
    msg = err.message;
  end
  assert(~isempty(strfind(msg, 'No pre-clustering information')), 'Expected preclustering error, got "%s"', msg);
end

% The STUDY editor clears clusters before calling std_checkset.
S = std_editset(STUDY, ALLEEG, 'commands', {{'remove' 3}}, 'updatedat', 'off');
assert(~isfield(S.etc, 'preclust'));

% A smaller ICA decomposition also forces a new parent cluster.
A = ALLEEG;
A(2).icaweights = A(2).icaweights(1:10, :);
A(2).icawinv = A(2).icawinv(:, 1:10);
A(2).icaact = [];
out = evalc('S = std_checkset(STUDY, A);');
assert(~isempty(strfind(out, 'Recreating empty clusters')));
assert(~isfield(S.etc, 'preclust'));
