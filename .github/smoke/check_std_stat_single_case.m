% std_stat skips the statistics when a design cell has a single case (issue 1414).
if ~exist('EEGep', 'var')
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end
args = {'condstats', 'on', 'groupstats', 'on'};

% 4 frequencies x 5 times x 3 channels x 8 cases from recorded epochs
y = double(permute(reshape(EEGep.data(1:3, 1:20, 1:8), 3, 4, 5, 8), [2 3 1 4]));
erp = squeeze(y(:, 1, 1, :));      % points x cases
tf  = squeeze(y(:, :, 1, :));      % frequencies x times x cases
layouts = { {erp(:,1) erp(:,2:8); erp(:,1)+.3 erp(:,2:8)*1.1}
            {tf(:,:,1) tf(:,:,2:8); tf(:,:,1)+.3 tf(:,:,2:8)*1.1}
            {tf(:,:,2:8) tf(:,:,1); tf(:,:,2:8)*1.1 tf(:,:,1)+.3}
            {y(:,:,:,1) y(:,:,:,2:8); y(:,:,:,1)+.3 y(:,:,:,2:8)*1.1} };
for k = 1:numel(layouts)
  msg = evalc('[pcond, pgroup, pinter] = std_stat(layouts{k}, args{:});');
  assert(strcmp(strtrim(msg), 'No statistics: at least one design cell has a single case'));
  assert(isempty(pcond) && isempty(pgroup) && isempty(pinter), 'Layout %d: statistics not skipped', k);
end

msg = evalc('std_stat(layouts{2}, ''condstats'', ''off'', ''groupstats'', ''off'');');
assert(isempty(msg));

% groups of 4 and 4: same values as statcond, for 3 and 4 dimensions
controls = { {tf(:,:,1:4) tf(:,:,5:8); tf(:,:,1:4)+.3 tf(:,:,5:8)*1.1}
             {y(:,:,:,1:4) y(:,:,:,5:8); y(:,:,:,1:4)+.3 y(:,:,:,5:8)*1.1} };
for k = 1:numel(controls)
  data = controls{k};
  [pcond, pgroup, pinter] = std_stat(data, args{:});
  [~, ~, refCond]  = statcond(data(:,2), 'paired', 'off', 'verbose', 'off');
  [~, ~, refGroup] = statcond(data(1,:), 'paired', 'off', 'verbose', 'off');
  [~, ~, refInter] = statcond(data, 'paired', 'off', 'verbose', 'off');
  assert(isequal(pcond{2}, squeeze(refCond)) && isequal(pgroup{1}, squeeze(refGroup)));
  assert(numel(pinter) == 3 && isequal(pinter{3}, squeeze(refInter{3})));
end

% a dimension of 1 before the cases does not hide them
one = {tf(:,1,1:4); tf(:,1,5:8)};
pcond = std_stat(one, 'condstats', 'on');
[~, ~, ref] = statcond(one, 'paired', 'off', 'verbose', 'off');
assert(isequal(pcond{1}, squeeze(ref)));

% whole plots: groups of 1 and 2 subjects
if ~exist('OCTAVE_VERSION', 'builtin')
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  E = pop_select(EEGep, 'trial', 1:20, 'channel', {'Pz' 'Cz'});
  E.icaact = []; E.icaweights = []; E.icasphere = []; E.icawinv = []; E.icachansind = [];
  T = {'S1' 'a' 'g1'; 'S1' 'b' 'g1'; 'S2' 'a' 'g2'; 'S2' 'b' 'g2'; 'S3' 'a' 'g2'; 'S3' 'b' 'g2'};
  for k = 1:6
    F = E;
    F.data = F.data * (1 + k/10);
    A(k) = pop_saveset(F, 'filename', [T{k,1} T{k,2} '.set'], 'filepath', folder);
    cmd{k} = {'index' k 'subject' T{k,1} 'condition' T{k,2} 'group' T{k,3}};
  end
  [S, A] = std_editset([], A, 'name', 'onecase', 'updatedat', 'off', 'commands', cmd);
  S.filepath = folder;
  S = std_makedesign(S, A, 1, 'variable1', 'condition', 'values1', {'a' 'b'}, 'variable2', 'group', 'values2', {'g1' 'g2'});
  [S, A] = std_precomp(S, A, {}, 'recompute', 'on', 'interp', 'off', 'erp', 'on', 'ersp', 'on', 'itc', 'on', ...
    'erspparams', {'cycles', 0, 'nfreqs', 10, 'ntimesout', 12, 'freqs', [4 64]});
  S = pop_statparams(S, 'condstats', 'on', 'groupstats', 'on');
  for channels = {{'Pz'}, {'Pz' 'Cz'}}
    opts = {'channels', channels{1}, 'noplot', 'on'};
    nchan = numel(channels{1});
    [~, d, ~, pgroup, pcond, pinter] = std_erpplot(S, A, opts{:});
    assert(isempty(pcond) && isempty(pgroup) && isempty(pinter));
    assert(isequal(cellfun(@(x) size(x, 2 + (nchan > 1)), d), [1 2; 1 2]));
    [~, d, ~, ~, pgroup, pcond, pinter] = std_erspplot(S, A, opts{:});
    assert(isempty(pcond) && isempty(pgroup) && isempty(pinter));
    assert(isequal(cellfun(@(x) size(x, 3 + (nchan > 1)), d), [1 2; 1 2]));
    [~, d, ~, ~, pgroup, pcond, pinter] = std_itcplot(S, A, opts{:});
    assert(isempty(pcond) && isempty(pgroup) && isempty(pinter));
    assert(isequal(cellfun(@(x) size(x, 3 + (nchan > 1)), d), [1 2; 1 2]));
  end
end
