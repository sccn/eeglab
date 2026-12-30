% Match saved spectral windows to the original recorded trials.
% std_savedat needs datetime, which Octave lacks (#1340).
if exist('OCTAVE_VERSION', 'builtin')
  return
end

check_windows(EEGep);

function check_windows(EEGep)
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  base = fullfile(folder, 'windows');
  E = pop_select(EEGep, 'trial', 1:20);
  E.data(:,:,2:2:end) = 10 * E.data(:,:,2:2:end);
  E.icaact = [];
  E = eeg_checkset(E);
  info = struct('cond', repmat({'a','b'}, 1, 10), 'id', num2cell(1:20));
  [W, rows] = match_samples(E, 0.5, [0 1]);
  assert(numel(rows) == 81 && nnz(mod(rows, 2)) == 40);
  for mode = {'psd', 'fft'}
    got = saved(base, E, info, mode{1}, 'on');
    ref = saved(base, W, info(rows), mode{1}, 'off');
    compare_spectra(got, ref, E.nbchan);
    a = std_gettrialsind(got.trialinfo, 'cond', {'a'});
    b = std_gettrialsind(got.trialinfo, 'cond', {'b'});
    assert(numel(a) == 40 && numel(b) == 41);
    assert(isequal(got.trialinfo, info(rows)));
  end

  % Windows can contain no trigger, or overlap and start before their trigger.
  [W, rows] = match_samples(E, 0.5, [0.125 0.375]);
  assert(isempty(W.event) && numel(rows) == 120);
  got = saved(base, E, info, 'fft', 'on', 'epochlim', [0.125 0.375]);
  assert(isequal(got.trialinfo, info(rows)));
  [~, rows] = match_samples(E, 0.37, [-0.25 0.75]);
  got = saved(base, E, info, 'fft', 'on', 'epochrecur', 0.37, 'epochlim', [-0.25 0.75]);
  assert(isequal(got.trialinfo, info(rows)));

  A = pop_select(E, 'trial', 1:3);
  B = pop_select(E, 'trial', 4:7);
  [~, a] = match_samples(A, 0.5, [0 1]);
  [~, b] = match_samples(B, 0.5, [0 1]);
  assert(numel(a) == 13 && numel(b) == 17);
  got = saved(base, [A B], info(1:7), 'fft', 'on');
  assert(isequal(got.trialinfo, info([a 3+b])));
  got = saved(base, [A B], info(1:2), 'fft', 'on');
  assert(isequal(got.trialinfo, info([ones(1,13) 2*ones(1,17)])));

  for selection = {[2 6 7], 2}
    ids = selection{1};
    got = saved(base, E, info, 'fft', 'on', 'trialindices', ids);
    ref = saved(base, pop_select(E, 'trial', ids), info(ids), 'fft', 'on');
    compare_spectra(got, ref, E.nbchan);
    assert(isequal(got.trialinfo, ref.trialinfo));
    assert(numel(got.trialinfo) == 4*numel(ids)+1);
  end

  got = saved(base, [A B], info(1:7), 'fft', 'on', 'trialindices', {[1 3], [2 4]});
  ref = saved(base, [pop_select(A, 'trial', [1 3]) pop_select(B, 'trial', [2 4])], ...
    info([1 3 5 7]), 'fft', 'on');
  compare_spectra(got, ref, E.nbchan);
  assert(isequal(got.trialinfo, ref.trialinfo));

  got = saved(base, [A B], info(1:7), 'fft', 'on', 'trialindices', {[1 3], 2});
  ref = saved(base, B, info(4:7), 'fft', 'on', 'trialindices', 2);
  assert(isequal(got.trialinfo(10:end), repmat(info(5), 1, 5)));
  assert(isequal(got.chan1(:,10:end), ref.chan1));

  cropped = A;
  cropped.data = A.data(:,1:256,:);
  cropped.pnts = 256;
  cropped.icaact = [];
  cropped.event = [];
  cropped.epoch = [];
  cropped = eeg_checkset(cropped);
  [~, rows] = match_samples(cropped, 0.5, [0 1]);
  got = saved(base, A, info(1:3), 'fft', 'on', 'timerange', A.times([1 257]));
  assert(isequal(got.trialinfo, info(rows)));
  got = saved(base, E, info, 'fft', 'off');
  assert(isequal(got.trialinfo, info));
  C = pop_loadset('filename', 'eeglab_data.set', 'filepath', 'sample_data/');
  C = pop_select(C, 'point', [1 5*C.srate]);
  assert(C.trials == 1 && C.pnts == 5*C.srate);
  [~, indices] = eeg_regepochs(C, 'extractepochs', 'off');
  assert(isempty(indices));
  got = saved(base, C, info(1), 'fft', 'off');
  % The original continuous path retains eight windows for this recording.
  assert(isequal(got.trialinfo, repmat(info(1), 1, 8)));
end

function S = saved(base, E, info, mode, continuous, varargin)
  std_spec(E, 'channels', {E(1).chanlocs.labels}, 'trialinfo', info, ...
    'specmode', mode, 'continuous', continuous, 'savetrials', 'on', ...
    'recompute', 'on', 'fileout', base, varargin{:});
  S = load([base '.datspec'], '-mat');
  assert(size(S.chan1, 2) == numel(S.trialinfo));
end

function compare_spectra(got, ref, nchan)
  assert(isequal(got.freqs, ref.freqs));
  for c = 1:nchan
    field = sprintf('chan%d', c);
    assert(isequal(got.(field), ref.(field)));
  end
end

function [W, rows] = match_samples(E, recur, limits)
  E.event = [];
  E.epoch = [];
  E.urevent = [];
  W = eeg_regepochs(eeg_epoch2continuous(E), recur, limits, NaN);
  raw = reshape(E.data(1,:,:), 1, []);
  rows = zeros(1, W.trials);
  for k = 1:W.trials
    starts = find(raw == W.data(1,1,k));
    starts = starts(starts + W.pnts - 1 <= numel(raw));
    hits = starts(arrayfun(@(i) isequal(raw(i:i+W.pnts-1), W.data(1,:,k)), starts));
    assert(isscalar(hits));
    rows(k) = ceil(hits/E.pnts);
    assert(hits + W.pnts - 1 <= rows(k)*E.pnts);
  end
end
