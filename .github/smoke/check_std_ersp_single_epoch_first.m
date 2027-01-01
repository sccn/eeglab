% A leading single epoch must keep the same latency axis as the intact recording.
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
if ~exist('OCTAVE_VERSION', 'builtin') && exist('parallel.Settings', 'class')
  poolSettings = parallel.Settings;
  poolAuto = poolSettings.Pool.AutoCreate;
  poolSettings.Pool.AutoCreate = false;
  restorePool = onCleanup(@() restore_pool(poolSettings, poolAuto));
end

sub = pop_select(EEGep, 'trial', 1:13);
P = [pop_select(sub, 'trial', 1) pop_select(sub, 'trial', 2:13)];
tf = {'cycles', 0, 'nfreqs', 8, 'ntimesout', 20, 'freqs', [4 64]};
opts = [tf {'recompute', 'on', 'savefile', 'off'}];
chan = {'channels', 1};
for args = {chan, [chan {'timelimits', [-500 1000]}], {'components', 1}}
  [X, t, f, params] = std_ersp(sub, opts{:}, args{1}{:});
  [Y, ty, fy, py] = std_ersp(P, opts{:}, args{1}{:});
  assert(isequal(t, ty) && isequal(f, fy) && isequaln(params, py));
  assert(max(abs(X(:) - Y(:))) == 0);
end

% Multi-epoch inputs and the two existing rejections are unchanged.
multi = [pop_select(sub, 'trial', 1:5) pop_select(sub, 'trial', 6:13)];
[X, t, f, params] = std_ersp(sub, opts{:}, chan{:});
[Y, ty, fy, py] = std_ersp(multi, opts{:}, chan{:});
assert(isequal(t, ty) && isequal(f, fy) && isequaln(params, py) && isequal(X, Y));
bad = {P([2 1]), P(1)};
messages = {'Trying to concatenate continuous and epoched datasets', 'The data is continuous'};
for k = 1:2
  rejected = false;
  try
    std_ersp(bad{k}, opts{:}, chan{:});
  catch err
    rejected = ~isempty(strfind(err.message, messages{k}));
  end
  assert(rejected);
end

% Round trip each split, then simulate older files without the epoch record.
raw = pop_select(EEG, 'channel', 1);
positive = pop_epoch(raw, {'square'}, [0.2 1.0]);
fast = pop_epoch(pop_resample(raw, 1000), {'square'}, [-0.2 0.8]);
sources = {sub, sub, positive, fast};
splits = {{1, 2:13}, {1, 2:6, 7:13}, {1, 2:13}, {1, 2:13}};
for k = 1:numel(sources)
  src = pop_select(sources{k}, 'trial', 1:13);
  [X, t, f] = std_ersp(src, opts{:}, chan{:});
  parts = cell(size(splits{k}));
  for j = 1:numel(parts)
    name = sprintf('part%d_%d.set', k, j);
    part = pop_select(src, 'trial', splits{k}{j});
    pop_saveset(part, 'filename', name, 'filepath', folder);
    parts{j} = pop_loadset('filename', name, 'filepath', folder);
  end
  disk = [parts{:}];
  assert(disk(1).xmin == 0 && ~isempty(eeg_epochtimes(disk(1))));
  if k == 1, saved = disk; end
  legacy = disk;
  legacy(1).etc = rmfield(legacy(1).etc, 'oneepoch');
  assert(isempty(eeg_epochtimes(legacy(1))));
  for datasets = {disk, legacy}
    [Y, ty, fy] = std_ersp(datasets{1}, opts{:}, chan{:});
    assert(isequal(t, ty) && isequal(f, fy) && max(abs(X(:) - Y(:))) == 0);
  end
end

if ~exist('OCTAVE_VERSION', 'builtin')
  one = pop_select(EEGep, 'channel', 1, 'trial', 1:13);
  pair = [pop_select(one, 'trial', 1) pop_select(one, 'trial', 2:13)];
  labels = {one.chanlocs(1).labels};
  opt = {'type', 'ersp', 'channels', labels, tf{:}, 'recompute', 'on', 'savetrials', 'on', ...
    'trialinfo', struct('condition', repmat({'x'}, 1, 13))};
  std_ersp(one, opt{:}, 'fileout', fullfile(folder, 'whole'));
  std_ersp(pair, opt{:}, 'fileout', fullfile(folder, 'split'));
  whole = load('-mat', fullfile(folder, 'whole.dattimef'));
  split = load('-mat', fullfile(folder, 'split.dattimef'));
  assert(isequal(whole.times, split.times) && max(abs(whole.chan1(:) - split.chan1(:))) == 0);

  % Compare two subjects made from the same trials, one intact and one split.
  intact = pop_saveset(sub, 'filename', 'intact.set', 'filepath', folder);
  [S, A] = std_editset([], [intact saved], 'name', 'epochlimits', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S1'} {'index' 2 'subject' 'S2'} {'index' 3 'subject' 'S2'}});
  S.filepath = folder;
  [S, A] = std_precomp(S, A, labels, 'recompute', 'on', 'savetrials', 'on', ...
    'ersp', 'on', 'itc', 'on', 'erspparams', [tf {'baseline', 0}]);
  [~, power, times] = std_readdata(S, A, 'channels', labels, 'datatype', 'ersp');
  [~, itc, itimes] = std_readdata(S, A, 'channels', labels, 'datatype', 'itc');
  assert(isequal(times, whole.times) && isequal(itimes, times));
  db = 10*log10(power{1} ./ mean(power{1}(:, times < 0, :), 2));
  assert(isequal(size(db), [8 20 2]) && isequal(db(:, :, 1), db(:, :, 2)));
  assert(isequal(size(itc{1}), [8 20 2]) && isequal(itc{1}(:, :, 1), itc{1}(:, :, 2)));
end
clear restorePool cleanup

function restore_pool(settings, enabled)
  settings.Pool.AutoCreate = enabled;
end
