% Blank text is a category only in a categorical design.
if exist('OCTAVE_VERSION', 'builtin'), return; end
check_blank(EEGep);

function check_blank(EEGep)
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  groups = {'patient', '', 'patient', ''};
  conditions = {'', '', 'task', 'task'};
  for k = 1:4
    E = pop_select(EEGep, 'trial', (k-1)*4 + (1:4), 'channel', {'Fz', 'Cz'});
    subject = sprintf('S%d', k);
    A(k) = pop_saveset(E, 'filename', [subject '.set'], 'filepath', folder);
    commands{k} = {'index' k 'subject' subject 'group' groups{k} 'condition' conditions{k}};
    epochs(:,:,k) = double(squeeze(E.data(std_chaninds(E, 'Fz'),:,:)));
  end
  [S, A] = std_editset([], A, 'name', 'blank', 'updatedat', 'off', 'commands', commands);
  S.filepath = folder;
  for k = 1:4
    [S.datasetinfo(k).trialinfo.cue] = deal('', 'target', '', 'target');
    [S.datasetinfo(k).trialinfo.missing] = deal([]);
  end
  S = std_makedesign(S, A, 1, 'variable1', 'group', 'variable2', '');
  assert(isequal(S.design(1).variable(1).value, {'', 'patient'}));
  % Without baseline correction, erspunit checks each design level for sensor units.
  [S, A] = std_precomp(S, A, {}, 'savetrials', 'on', 'erp', 'on', 'spec', 'on', ...
    'ersp', 'on', 'erspparams', {'cycles', 0, 'nfreqs', 10, 'ntimesout', 10, 'freqs', [4 64], 'baseline', NaN});
  opts = {'channels', {'Fz'}, 'noplot', 'on'};
  [~, data] = std_erpplot(S, A, opts{:});
  assert(numel(data) == 2);
  check_erp(data{1}, epochs(:,:,[2 4]));
  check_erp(data{2}, epochs(:,:,[1 3]));

  [~, spectra] = std_specplot(S, A, opts{:});
  [~, power] = std_erspplot(S, A, opts{:});
  for cells = {spectra, power}
    assert(numel(cells{1}) == 2 && all(cellfun(@(x) size(x, ndims(x)) == 2, cells{1}(:))));
  end

  figures = findall(groot, 'Type', 'figure');
  closePlots = onCleanup(@() close(setdiff(findall(groot, 'Type', 'figure'), figures)));
  std_erpplot(S, A, 'channels', {'Fz'});
  std_erspplot(S, A, 'channels', {'Fz'});
  clear closePlots

  C = std_makedesign(S, A, 1, 'variable1', 'condition', 'values1', {'', 'task'}, 'variable2', '');
  [~, data] = std_erpplot(C, A, opts{:});
  assert(numel(data) == 2);
  check_erp(data{1}, epochs(:,:,[1 2]));
  check_erp(data{2}, epochs(:,:,[3 4]));

  B = std_makedesign(S, A, 1, 'variable1', 'condition', 'values1', {'', 'task'}, ...
    'variable2', 'group', 'values2', {'', 'patient'});
  [~, data] = std_erpplot(B, A, opts{:});
  assert(isequal(size(data), [2 2]));
  subjects = [2 1; 4 3];
  for k = 1:4
    check_erp(data{k}, epochs(:,:,subjects(k)));
  end

  T = std_makedesign(S, A, 1, 'variable1', 'cue', 'values1', {'', 'target'}, 'variable2', '');
  [~, data] = std_erpplot(T, A, opts{:});
  assert(numel(data) == 2);
  check_erp(data{1}, epochs(:,[1 3],:));
  check_erp(data{2}, epochs(:,[2 4],:));

  % An empty numeric field still selects no trials.
  factor = struct('label', 'missing', 'value', {{''}}, 'vartype', 'categorical');
  files = dir(fullfile(folder, '*.daterp'));
  data = std_readfile(fullfile(folder, files(1).name), 'channels', {'Fz'}, 'designvar', factor);
  assert(iscell(data) && isempty(data{1}));

  trials = struct('group', groups, 'score', {1, 2, 3, 4});
  failed = false;
  try
    std_gettrialsind(trials, 'group', '');
  catch err
    failed = contains(err.message, 'Type error - excepting string numerical for field group');
  end
  assert(failed);
  [indices, scores] = std_gettrialsind(trials, 'score', '');
  assert(isequal(indices(:)', 1:4) && isequal(scores, 1:4));
end

function check_erp(actual, epochs)
  expected = squeeze(mean(epochs, 2));
  actual = squeeze(double(actual));
  assert(isequal(size(actual), size(expected)));
  assert(norm(actual(:) - expected(:)) < 1e-3 * norm(expected(:)));
end
