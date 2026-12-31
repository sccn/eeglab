% Either dataset sharing an ICA must remain readable in both clusters.
if ~exist('OCTAVE_VERSION', 'builtin')
  if ~exist('EEGep', 'var')
    EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
  end
  check_shared_ica(EEGep);
end

function check_shared_ica(EEGep)
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  [S, A] = make_study(EEGep, folder, 1:2);
  for k = 1:2
    [T, B] = std_substudy(S, A, 'dataset', k);
    assert(isequaln(T.cluster(2).sets, [1 1; NaN NaN]));
    assert(isequal(T.cluster(2).comps, [1 2]));
    assert(isequaln(T.cluster(1).sets, repmat([1; NaN], 1, 32)));

    % Build the reference from the retained epochs alone, with separate measure files.
    refdir = fullfile(folder, sprintf('ref%d', k));
    mkdir(refdir);
    [R, C] = make_study(EEGep, refdir, k);
    actual = read_measures(T, B);
    expected = read_measures(R, C);
    assert(isequaln(actual, expected));
  end

  T = std_substudy(S, A, 'dataset', 2, 'rmdat', 'off');
  assert(isequaln(T.cluster(2).sets, [2 2; NaN NaN]));

  % Preserve survivor order and drop the component with no remaining dataset.
  [S, A] = make_study(EEGep, folder, 1:3);
  S.cluster(2).sets = [1 1; 2 1; 3 1];
  T = std_substudy(S, A, 'dataset', [2 3]);
  assert(isequaln(T.cluster(2).sets, [1; 2; NaN]));
  assert(isequal(T.cluster(2).comps, 1));
end

function [S, A] = make_study(EEGep, folder, indices)
  epochs = {1:17, 18:37, 38:EEGep.trials};
  conditions = 'abc';
  for i = 1:numel(indices)
    k = indices(i);
    eeg = pop_select(EEGep, 'trial', epochs{k});
    eeg.subject = 'S01';
    eeg.session = 1;
    eeg.condition = conditions(k);
    A(i) = pop_saveset(eeg_checkset(eeg), 'filename', [conditions(k) '.set'], 'filepath', folder);
    cmd{i} = {'index', i, 'subject', 'S01', 'session', 1, 'condition', conditions(k)};
  end
  [S, A] = std_editset([], A, 'updatedat', 'off', 'commands', cmd);
  S.filepath = folder;
  S.cluster(2).name = 'Shared ICA';
  S.cluster(2).sets = repmat((1:numel(indices))', 1, 2);
  S.cluster(2).comps = [1 2];
  S.cluster(2).parent = {S.cluster(1).name};
  S.cluster(2).child = {};
  S.cluster(1).child = {S.cluster(2).name};
end

function measures = read_measures(S, A)
  S = std_makedesign(S, A, 1, 'variable1', '');
  [S, A] = std_precomp(S, A, 'components', 'recompute', 'on', 'scalp', 'on', ...
      'erp', 'on', 'spec', 'on', 'savetrials', 'on', 'specparams', {'specmode', 'fft'});
  ncomp = [32 2];
  for c = 1:2
    [~, sp] = std_specplot(S, A, 'clusters', c, 'noplot', 'on');
    [~, erp] = std_erpplot(S, A, 'clusters', c, 'noplot', 'on');
    assert(isequal(size(sp{1}), [191 ncomp(c)]));
    assert(isequal(size(erp{1}), [384 ncomp(c)]));
    measures(c,:) = {sp{1}, erp{1}};
  end
end
