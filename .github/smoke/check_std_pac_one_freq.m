% A single amplitude frequency still has one column per selected time.
if exist('OCTAVE_VERSION', 'builtin')
  return
end

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
E = pop_select(EEGep, 'trial', 1:20);
E = pop_saveset(E, 'filename', 'S1.set', 'filepath', folder);
E = pop_loadset('filename', 'S1.set', 'filepath', folder);
L = {E.chanlocs.labels};
chan = {'channels1', L(1), 'channels2', L(2)};
opts = {'freqphase', 10, 'timesout', -200:50:1000};
window = {'timerange', [0 200]};
for method = {{}, {'method', 'corrsin'}}
  request = [chan opts {'freqs', 20} method{1}];
  [allPac, ~, ~, p] = std_pac(E, request{:}, 'recompute', 'on');
  assert(isequal(size(allPac), [1 25]), 'Expected 1 x 25, got %s', mat2str(size(allPac)));
  keep = p.times >= 0 & p.times <= 200;
  for recompute = {'on', 'off'}
    [X, a, b] = std_pac(E, request{:}, window{:}, 'recompute', recompute{1});
    assert(isequal(size(X), [1 4]) && isequal(sort([numel(a) numel(b)]), [1 4]));
    assert(isequaln(X, allPac(:,keep)));
  end
end

pairs = [{'channels1', L(1:2), 'channels2', L(3), 'freqs', 20} opts];
allPairs = std_pac(E, pairs{:}, 'recompute', 'on');
assert(isequal(size(allPairs), [2 1 1 25]));
X = std_pac(E, pairs{:}, window{:});
assert(isequal(size(X), [2 1 1 4]) && isequaln(X, allPairs(:,:,:,keep)));

X = std_pac(E, 'components1', 1, 'components2', 2, 'freqs', 20, opts{:}, window{:});
assert(isequal(size(X), [1 4]));
X = std_pac(E, chan{:}, 'freqs', [20 40], 'nfreqs', 4, opts{:}, window{:});
assert(isequal(size(X), [4 4]));
clear cleanup
