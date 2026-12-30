% Change sensor metadata on the same recorded epochs and read the actual colorbars.
if exist('OCTAVE_VERSION', 'builtin'), return; end
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
other = pop_select(EEGep, 'trial', 4:6);
EEGep = pop_select(EEGep, 'trial', 1:3);
for k = 1:2
  EEGep.subject = sprintf('S%02d', k);
  A(k) = pop_saveset(EEGep, 'filename', [EEGep.subject '.set'], 'filepath', folder);
end
commands = {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}};
[S, A] = std_editset([], A, 'updatedat', 'off', 'commands', commands);
S.filepath = folder;
S = pop_statparams(S, 'singletrials', 'off', 'condstats', 'off', 'groupstats', 'off');
opts = {'savetrials', 'on', 'recompute', 'on', 'ersp', 'on', 'itc', 'on'};
base = {'cycles', [3 0.5], 'nfreqs', 12, 'ntimesout', 30, 'baseline', NaN, 'trialbase', 'off'};
cz = std_chaninds(A(1), 'Cz');
pair = {'Cz', 'Pz'};
M = A;
for k = 1:2
  [M(k).chanlocs.type] = deal('MEGMAG');
  [M(k).chanlocs.unit] = deal('T');
end
G = M;
for k = 1:2
  [G(k).chanlocs.type] = deal('MEGPLANAR');
  [G(k).chanlocs.unit] = deal('T/m');
end
for scale = {'log', 'abs'}
  args = [opts {'erspparams', [base {'scale', scale{1}}]}];
  S.cache = [];
  S = std_precomp(S, A, {}, args{:});
  S = std_precomp(S, A, 'components', args{:});
  sets = S.cluster(1).sets;
  C = std_createclust(S, A, 'clusterind', sets, 'algorithm', {'manual'});
  mag = 'T^{2}'; grad = '(T/m)^{2}'; mixed = 'unit^{2}'; eeg = '\muV^{2}';
  if strcmp(scale, 'log')
    mag = '10*log10(T^{2})'; grad = '10*log10((T/m)^{2})';
    mixed = '10*log10(unit^{2})'; eeg = '10*log10(\muV^{2})';
  end
  checkunit(S, M, mag, 'channels', {'Cz'});
  checkunit(S, G, grad, 'channels', pair, 'averagechan', 'on', 'averagemode', 'ave');
  checkunit(S, A, eeg, 'channels', {'Cz'});
  B = M;
  B(2).chanlocs(cz).unit = 'fT';
  checkunit(S, B, mixed, 'channels', {'Cz'});
  checkunit(S, B, mag, 'channels', {'cz'}, 'subject', 'S01');
  one = std_makedesign(S, A, 2, 'subjselect', {'S01'});
  checkunit(one, B, mag, 'channels', {'Cz'});
  B(2).chanlocs = rmfield(B(2).chanlocs, 'unit');
  checkunit(S, B, mixed, 'channels', {'Cz'});
  checkunit(C, B, mixed, 'clusters', 1);
  B = M;
  B(1).chanlocs(cz).type = 'EEG';
  checkunit(S, B, mixed, 'channels', pair, 'averagechan', 'on', 'averagemode', 'rms');
  B = [M(1) G(2)];
  checkunit(C, B, {mag, grad}, 'clusters', [2 3]);
  checkunit(C, B, mixed, 'clusters', 1);
  checkunit(C, B, grad, 'clusters', 1, 'comps', find(sets == 2, 1));
  params = struct('baseline', NaN, 'scale', scale{1}, 'basenorm', 'on');
  assert(strcmp(newtimefpowerunit(params), eeg));
  assert(strcmp(newtimefpowerunit(params, '\muV'), eeg));
  assert(strcmp(newtimefpowerunit(params, 'T'), mag));
end

% Add a bipolar channel after ICA. Its unit must not affect the cluster.
% The datasets are saved with it, since measures belong to the data on disk.
T = C;
T.cache = [];
T.filepath = fullfile(folder, 'bipolar');
mkdir(T.filepath);
[T.datasetinfo.filepath] = deal(T.filepath);
B = M;
B(1).data(end+1,:,:) = B(1).data(cz,:,:) - B(1).data(std_chaninds(A(1), 'Pz'),:,:);
B(1).nbchan = B(1).nbchan + 1;
B(1).chanlocs(end+1).labels = 'Cz-Pz';
B(1).chanlocs(end).type = 'EEG';
B(1) = eeg_checkset(B(1));
assert(~ismember(B(1).nbchan, B(1).icachansind));
for k = 1:2
  B(k) = pop_saveset(B(k), 'filename', A(k).filename, 'filepath', T.filepath);
end
T = std_precomp(T, B, 'components', args{:});
checkunit(T, B, mag, 'clusters', 2);
checkunit(S, M, 'ITC', 'channels', {'Cz'}, 'datatype', 'itc');
for trialbase = {'on', 'full'}
  params = struct('baseline', NaN, 'trialbase', trialbase{1});
  assert(strcmp(newtimefpowerunit(params, 'T'), 'dB'));
  params.basenorm = 'on';
  assert(strcmp(newtimefpowerunit(params, 'T'), '10*log(std.)'));
  params.scale = 'abs';
  assert(strcmp(newtimefpowerunit(params, 'T'), 'std.'));
  params.basenorm = 'off';
  assert(strcmp(newtimefpowerunit(params, 'T'), 'ratio to baseline'));
end

% S01 has two recordings in one subject file, with one ICA across both rows.
other.subject = 'S01';
B = A;
B(3) = pop_saveset(other, 'filename', 'S01b.set', 'filepath', folder);
[P, B] = std_editset([], B, 'updatedat', 'off', 'commands', ...
  {{'index' 1 'subject' 'S01' 'condition' 'a'} {'index' 2 'subject' 'S02' 'condition' 'a'} ...
   {'index' 3 'subject' 'S01' 'condition' 'b'}});
P.filepath = folder;
P = std_precomp(P, B, {}, args{:});
P = std_precomp(P, B, 'components', args{:});
P = std_makedesign(P, B, 1, 'variable1', '', 'variable2', '');
for k = 1:3
  [B(k).chanlocs.type] = deal('MEGMAG');
  [B(k).chanlocs.unit] = deal('T');
end
[B(3).chanlocs.unit] = deal('fT');
assert(size(P.cluster(1).sets, 1) == 2);
checkunit(P, B, mixed, 'channels', {'Cz'});
checkunit(P, B, mixed, 'clusters', 1);
P = std_makedesign(P, B, 2, 'variable1', 'condition', 'values1', {'a'});
checkunit(P, B, mag, 'channels', {'Cz'});
checkunit(P, B, mag, 'clusters', 1);

% Only S01b lacks a numeric event field. It has no trial in a design on it.
for k = 1:2
  [P.datasetinfo(k).trialinfo.load] = deal(1, 2, 2);
end
P = std_precomp(P, B, {}, args{:});
P = std_precomp(P, B, 'components', args{:});
P = std_makedesign(P, B, 3, 'variable1', 'load', 'values1', {1 2});
checkunit(P, B, mag, 'channels', {'Cz'});
checkunit(P, B, mag, 'clusters', 1);
P = std_makedesign(P, B, 4, 'variable1', 'load', 'vartype1', 'continuous');
checkunit(P, B, mag, 'channels', {'Cz'});

% Cz is interpolated only in S02. Its inputs have a different unit from S01.
A(2) = pop_select(A(2), 'nochannel', {'Cz'});
A(2) = pop_saveset(A(2), 'filename', 'S02.set', 'filepath', folder);
[I, A] = std_editset([], A, 'updatedat', 'off', 'commands', commands);
I.filepath = folder;
I = std_precomp(I, A, {}, 'interp', 'on', args{:});
M(2) = A(2);
[M(2).chanlocs.type] = deal('MEGMAG');
[M(2).chanlocs.unit] = deal('fT');
checkunit(I, M, 'fT^{2}', 'channels', {'Cz'}, 'subject', 'S02');
checkunit(I, M, mixed, 'channels', {'Cz'});

% Without interpolation, S02 has no Cz and only S01 contributes.
I = std_precomp(I, A, {}, 'interp', 'off', args{:});
checkunit(I, M, mag, 'channels', {'Cz'});
clear cleanup

function checkunit(S, A, expected, varargin)
  if ischar(expected), expected = {expected}; end
  [~, v, t, f, g, c, p] = std_erspplot(S, A, varargin{:});
  cb = findobj(gcf, 'tag', 'cbar');
  [~, order] = sort(arrayfun(@(a) a.Position(1), cb));
  labels = arrayfun(@(a) a.Title.String, cb(order), 'UniformOutput', false);
  close(gcf);
  assert(isequal(labels(:), expected(:)), 'Expected %s, got %s', strjoin(expected), strjoin(labels));
  if numel(expected) == 1
    [~, vn, tn, fn, gn, cn, pn] = std_erspplot(S, A, varargin{:}, 'noplot', 'on');
    % Plotting can insert a singleton channel dimension after averaging.
    assert(isequaln({t, f, g, c, p}, {tn, fn, gn, cn, pn}));
    assert(isequal(size(v), size(vn)));
    for k = 1:numel(v)
      assert(isequaln(squeeze(v{k}), squeeze(vn{k})));
    end
  end
end
