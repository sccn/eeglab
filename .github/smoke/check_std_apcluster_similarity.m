% std_apcluster must give similarities (minus the distances) to apcluster
if ~exist('apcluster', 'file') || ~exist('pdist', 'file') || ~exist('squareform', 'file')
  fprintf('Skipping std_apcluster check (apcluster from LIMO, pdist or squareform is not on the path).\n');
  return;
end

% Three well separated groups of 20 points in 3-D, made without random numbers
t = (1:20)';
jitter = [sin(t) cos(2*t) sin(3*t+1)];
clustdata = [jitter; jitter+10; jitter-10];
group = reshape(repmat(1:3, 20, 1), [], 1);

rngState = rng; % apcluster leaves MATLAB in its legacy random generator mode
[idx, c, sumd] = std_apcluster(clustdata);
rng(rngState);

assert(size(c, 1) == 3, 'std_apcluster found %d clusters instead of 3', size(c, 1));
assert(isequal(idx(:), group), 'std_apcluster clusters do not match the three groups');
assert(all(sumd >= 0) && sum(sumd)/60 < 3, 'std_apcluster points are far from their cluster center');
fprintf('std_apcluster check ran: %d clusters, mean distance to the center %.2f\n', size(c, 1), sum(sumd)/60);
