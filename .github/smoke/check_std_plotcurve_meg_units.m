% Compare the same recorded measurements with different sensor metadata.
if exist('OCTAVE_VERSION', 'builtin'), return; end
other = pop_select(EEGep, 'trial', 4:6);
EEGep = pop_select(EEGep, 'trial', 1:3);
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
for k = 1:2
  EEGep.subject = sprintf('S%02d', k);
  A(k) = pop_saveset(EEGep, 'filename', [EEGep.subject '.set'], 'filepath', folder);
end
[S, A] = std_editset([], A, 'name', 'units', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
S.filepath = folder;
S = std_precomp(S, A, {}, 'erp', 'on', 'recompute', 'on');
M = A;
for k = 1:2
  [M(k).chanlocs.type] = deal('MEGMAG');
  [M(k).chanlocs.unit] = deal('T');
end
cz = std_chaninds(A(1), 'Cz');
pair = {'Cz', 'Pz'};
checkcurve(@std_erpplot, S, A, M, 'Amplitude (T)', 'channels', {'Cz'});
checkcurve(@std_erpplot, S, A, M, 'Amplitude (T)', 'channels', pair, 'averagechan', 'on');
G = M;
for k = 1:2
  [G(k).chanlocs.unit] = deal('T/m');
  [G(k).chanlocs.type] = deal('MEGPLANAR');
end
checkcurve(@std_erpplot, S, A, G, 'Amplitude (T/m)', 'channels', {'Cz'});
checkcurve(@std_erpplot, S, A, G, 'Amplitude (RMS T/m)', 'channels', pair, 'averagechan', 'rms');
mixed = M;
for k = 1:2
  mixed(k).chanlocs(cz).unit = 'T/m';
end
checkcurve(@std_erpplot, S, A, mixed, 'Amplitude (RMS unit)', 'channels', pair, 'averagechan', 'rms');
for k = 1:2
  mixed(k).chanlocs(cz).type = 'EEG';
  mixed(k).chanlocs(cz).unit = 'uV';
end
checkcurve(@std_erpplot, S, A, mixed, 'Amplitude (unit)', 'channels', pair, 'averagechan', 'on');

% A merged location would only report the first subject's unit.
mixed = M;
mixed(2).chanlocs(cz).unit = 'fT';
checkcurve(@std_erpplot, S, A, mixed, 'Amplitude (unit)', 'channels', {'Cz'});
checkcurve(@std_erpplot, S, A, mixed, 'Amplitude (fT)', 'channels', {'cz'}, 'subject', 'S02');
one = std_makedesign(S, A, 2, 'subjselect', {'S01'});
checkcurve(@std_erpplot, one, A, mixed, 'Amplitude (T)', 'channels', {'Cz'});
mixed(2).chanlocs = rmfield(mixed(2).chanlocs, 'unit');
checkcurve(@std_erpplot, S, A, mixed, 'Amplitude (unit)', 'channels', {'Cz'});

S = std_precomp(S, A, 'components', 'erp', 'on', 'scalp', 'on', 'recompute', 'on');
sets = S.cluster(1).sets;
assert(isequal(size(sets), [1 64]));
S = std_createclust(S, A, 'clusterind', sets, 'algorithm', {'manual'});
both = [M(1) G(2)];
checkcurve(@std_erpplot, S, A, both, {'Amplitude (T)', 'Amplitude (T/m)'}, 'clusters', [2 3]);
checkcurve(@std_erpplot, S, A, both, 'Amplitude (unit)', 'clusters', 1);
checkcurve(@std_erpplot, S, A, both, 'Amplitude (T/m)', 'clusters', 1, 'comps', find(sets == 2, 1));
checkcurve(@std_erpplot, S, A, mixed, 'Amplitude (unit)', 'clusters', 1);

% A recorded bipolar derivation added after ICA is not an ICA input.
% The datasets are saved with it, since measures belong to the data on disk.
T = S;
T.cache = [];
T.filepath = fullfile(folder, 'bipolar');
mkdir(T.filepath);
[T.datasetinfo.filepath] = deal(T.filepath);
aux = M;
for k = 1:2
  aux(k).data(end+1,:,:) = aux(k).data(cz,:,:) - aux(k).data(std_chaninds(A(k), 'Pz'),:,:);
  aux(k).nbchan = aux(k).nbchan + 1;
  aux(k).chanlocs(end+1).labels = 'Cz-Pz';
  aux(k).chanlocs(end).type = 'EEG';
  aux(k).chanlocs(end).unit = 'uV';
  aux(k) = pop_saveset(eeg_checkset(aux(k)), 'filename', A(k).filename, 'filepath', T.filepath);
  assert(~ismember(aux(k).nbchan, aux(k).icachansind));
end
T = std_precomp(T, aux, 'components', 'erp', 'on', 'scalp', 'on', 'recompute', 'on');
same = aux;
for k = 1:2
  same(k).chanlocs(end).type = 'MEGMAG';
  same(k).chanlocs(end).unit = 'T';
end
checkcurve(@std_erpplot, T, same, aux, 'Amplitude (T)', 'clusters', 1);
aux(1).chanlocs(cz).unit = 'T/m';
checkcurve(@std_erpplot, T, same, aux, 'Amplitude (unit)', 'clusters', 2);

for mode = {'psd', 'fft'}
  S.cache = [];
  for target = {'channels', 'components'}
    S = std_precomp(S, A, target{1}, 'spec', 'on', 'recompute', 'on', ...
      'specparams', {'specmode', mode{1}});
  end
  if strcmp(mode{1}, 'fft')
    mag = 'Log Power 10*log_{10}(T^{2})';
    grad = 'Log Power 10*log_{10}((T/m)^{2})';
    rms = 'RMS(10*log_{10}((T/m)^{2}))';
    neutral = 'Log Power 10*log_{10}(unit^{2})';
  elseif license('checkout', 'Signal_Toolbox') && exist('pwelch', 'file')
    mag = 'Log Power Spectral Density 10*log_{10}(T^{2}/Hz)';
    grad = 'Log Power Spectral Density 10*log_{10}((T/m)^{2}/Hz)';
    rms = 'RMS(10*log_{10}((T/m)^{2}/Hz))';
    neutral = 'Log Power Spectral Density 10*log_{10}(unit^{2}/Hz)';
  else
    mag = 'Spectrum (dB)';
    grad = mag;
    rms = 'RMS of spectrum (dB)';
    neutral = mag;
  end
  checkcurve(@std_specplot, S, A, M, mag, 'channels', {'Cz'});
  checkcurve(@std_specplot, S, A, G, grad, 'channels', {'Cz'});
  checkcurve(@std_specplot, S, A, G, rms, 'channels', pair, 'averagechan', 'rms');
  checkcurve(@std_specplot, S, A, both, neutral, 'channels', {'Cz'});
  checkcurve(@std_specplot, S, A, both, {mag, grad}, 'clusters', [2 3]);
  checkcurve(@std_specplot, S, A, both, neutral, 'clusters', 1);
end

% Direct calls must still support old untyped locations and all dB modes.
keys = {'ms', 'rmsms', 'hz', 'rmshz', 'hzpsd', 'rmshzpsd', 'hzdb', 'rmshzdb', 'hzdev'};
labels = {'Potential (\muV)', 'Potential (RMS \muV)', ...
  'Log Power 10*log_{10}(\muV^{2})', 'RMS(10*log_{10}(\muV^{2}))', ...
  'Log Power Spectral Density 10*log_{10}(\muV^{2}/Hz)', 'RMS(10*log_{10}(\muV^{2}/Hz))', ...
  'Spectrum (dB)', 'RMS of spectrum (dB)', 'Deviation from subject mean (dB)'};
[~, v, x] = std_erpplot(S, A, 'channels', {'Cz'}, 'noplot', 'on');
eeg = A(1).chanlocs(cz);
eeg.type = 'EEG';
for loc = {eeg, rmfield(eeg, 'type'), G(1).chanlocs(cz)}
  for k = 1:length(keys)
    std_plotcurve(x, v, 'unitx', keys{k}, 'chanlocs', loc{1});
    label = get(get(gca, 'ylabel'), 'string');
    close(gcf);
    expected = labels{k};
    if isequaln(loc{1}, G(1).chanlocs(cz))
      expected = strrep(expected, '\muV', '(T/m)');
      if k == 1, expected = 'Amplitude (T/m)'; end
      if k == 2, expected = 'Amplitude (RMS T/m)'; end
    end
    assert(strcmp(label, expected), 'Expected %s, got %s', expected, label);
  end
end

% Two conditions from S01 share one file. An averaged set index omits one.
other.subject = 'S01';
B = A;
B(3) = pop_saveset(other, 'filename', 'S01b.set', 'filepath', folder);
[P, B] = std_editset([], B, 'updatedat', 'off', 'commands', ...
  {{'index' 1 'subject' 'S01' 'condition' 'a'} {'index' 2 'subject' 'S02' 'condition' 'a'} ...
   {'index' 3 'subject' 'S01' 'condition' 'b'}});
P.filepath = folder;
P = std_precomp(P, B, {}, 'erp', 'on', 'recompute', 'on');
P = std_makedesign(P, B, 1, 'variable1', '', 'variable2', '');
C = B;
for k = 1:3
  [C(k).chanlocs.type] = deal('MEGMAG');
  [C(k).chanlocs.unit] = deal('T');
end
[C(3).chanlocs.unit] = deal('fT');
checkcurve(@std_erpplot, P, B, C, 'Amplitude (unit)', 'channels', {'Cz'});
% The two S01 conditions also share one ICA decomposition across rows.
P = std_precomp(P, B, 'components', 'erp', 'on', 'scalp', 'on', 'recompute', 'on');
assert(size(P.cluster(1).sets, 1) == 2);
checkcurve(@std_erpplot, P, B, C, 'Amplitude (unit)', 'clusters', 1);
P = std_makedesign(P, B, 2, 'variable1', 'condition', 'values1', {'a'});
% Different event fields across subjects are valid for this design.
[P.datasetinfo(2).trialinfo.extra] = deal(1);
lastwarn('');
checkcurve(@std_erpplot, P, B, C, 'Amplitude (T)', 'clusters', 1);
assert(~contains(lastwarn, 'Trial information (event) field differ'));
lastwarn('');
checkcurve(@std_erpplot, P, B, C, 'Amplitude (T)', 'channels', {'Cz'});
assert(~contains(lastwarn, 'Trial information (event) field differ'));

% Without interpolation, only S01 contributes to Cz.
A(2) = pop_select(A(2), 'nochannel', {'Cz'});
A(2) = pop_saveset(A(2), 'filename', 'S02.set', 'filepath', folder);
[I, A] = std_editset([], A, 'updatedat', 'off', 'commands', ...
  {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
I.filepath = folder;
I = std_precomp(I, A, {}, 'interp', 'off', 'erp', 'on', 'spec', 'on', ...
  'specparams', {'specmode', 'fft'}, 'recompute', 'on');
M(2) = A(2);
[M(2).chanlocs.type] = deal('MEGPLANAR');
[M(2).chanlocs.unit] = deal('T/m');
mixed = M;
mixed(1).chanlocs(cz).type = 'EEG';
mixed(1).chanlocs(cz).unit = 'uV';
checkcurve(@std_erpplot, I, A, mixed, 'Potential (\muV)', 'channels', {'Cz'});
checkcurve(@std_specplot, I, A, mixed, 'Log Power 10*log_{10}(\muV^{2})', 'channels', {'Cz'});
checkcurve(@std_erpplot, I, A, M, 'Amplitude (T)', 'channels', {'Cz'});
checkcurve(@std_specplot, I, A, M, 'Log Power 10*log_{10}(T^{2})', 'channels', {'Cz'});

% With interpolation, Cz also uses the remaining located sensors of S02.
I = std_precomp(I, A, {}, 'interp', 'on', 'erp', 'on', 'spec', 'on', ...
  'specparams', {'specmode', 'fft'}, 'recompute', 'on');
[M(2).chanlocs.type] = deal('MEGMAG');
[M(2).chanlocs.unit] = deal('fT');
checkcurve(@std_erpplot, I, A, M, 'Amplitude (fT)', 'channels', {'Cz'}, 'subject', 'S02');
checkcurve(@std_erpplot, I, A, M, 'Amplitude (unit)', 'channels', {'Cz'});
checkcurve(@std_specplot, I, A, M, 'Log Power 10*log_{10}(fT^{2})', 'channels', {'Cz'}, 'subject', 'S02');
checkcurve(@std_specplot, I, A, M, 'Log Power 10*log_{10}(unit^{2})', 'channels', {'Cz'});
M(2).chanlocs(1).unit = 'T';
checkcurve(@std_erpplot, I, A, M, 'Amplitude (unit)', 'channels', pair, 'averagechan', 'on', 'subject', 'S02');
clear cleanup

function checkcurve(plotfn, S, A, M, expected, varargin)
  if ischar(expected), expected = {expected}; end
  datasets = {A, M};
  for pass = 1:2
    [~, values, grid, group, cond, inter] = plotfn(S, datasets{pass}, varargin{:});
    ax = findobj(gcf, 'type', 'axes');
    assert(numel(ax) == numel(expected));
    [~, order] = sort(arrayfun(@(a) a.Position(1), ax));
    result = {values, grid, group, cond, inter};
    for i = 1:numel(ax)
      a = ax(order(i));
      lines = findobj(a, 'type', 'line');
      assert(~isempty(lines));
      result{end+1} = {a.XLim, a.YLim, get(lines, 'XData'), get(lines, 'YData')};
      if pass == 2
        assert(strcmp(a.YLabel.String, expected{i}), 'Expected %s, got %s', expected{i}, a.YLabel.String);
      end
    end
    close(gcf);
    if pass == 1, baseline = result; else, assert(isequaln(result, baseline)); end
  end
end
