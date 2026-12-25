% Spectrum units follow the channels plotted, without rescaling the data.
locs = EEG.chanlocs(1:4);
assert(strcmp(eeg_chanunit([]), '\muV'));
assert(strcmp(eeg_chanunit(EEG.chanlocs), '\muV'));
[locs.type] = deal('megmag');
if isfield(locs, 'unit'), locs = rmfield(locs, 'unit'); end
assert(strcmp(eeg_chanunit(locs), 'unit'));
[locs.unit] = deal('unknown');
assert(strcmp(eeg_chanunit(locs), 'unit'));
[locs.unit] = deal('T');
assert(strcmp(eeg_chanunit(locs), 'T'));
[locs(3:4).type] = deal('megplanar');
[locs(3:4).unit] = deal('T/m');
assert(strcmp(eeg_chanunit(locs(3:4)), '(T/m)'));
assert(strcmp(eeg_chanunit(locs), 'unit'));
[locs(3:4).type] = deal('eeg');
[locs(3:4).unit] = deal('V');
assert(strcmp(eeg_chanunit(locs(3:4)), '\muV'));
assert(strcmp(eeg_chanunit(locs), 'unit'));
[locs.type] = deal('MEGMAG');
[locs.unit] = deal('fT');
assert(strcmp(eeg_chanunit(locs), 'fT'));
locs(1).type = 'refmag';
locs(2).type = 'refgrad';
assert(strcmp(eeg_chanunit(locs), 'fT'));
locs(1).type = [];
assert(strcmp(eeg_chanunit(locs), 'unit'));

if ~exist('OCTAVE_VERSION', 'builtin')
  figure('visible', 'off');
  eegSpec = spectopo(EEG.data(1:4,:), EEG.pnts, EEG.srate, ...
    'chanlocs', EEG.chanlocs(1:4), 'verbose', 'off');
  assert(strcmp(get(get(gca, 'ylabel'), 'string'), 'Log Power Spectral Density 10*log_{10}(\muV^{2}/Hz)'));
  close(gcf);

  [locs.type] = deal('megmag');
  [locs.unit] = deal('T');
  figure('visible', 'off');
  megSpec = spectopo(EEG.data(1:4,:), EEG.pnts, EEG.srate, 'chanlocs', locs, 'verbose', 'off');
  assert(strcmp(get(get(gca, 'ylabel'), 'string'), 'Log Power Spectral Density 10*log_{10}(T^{2}/Hz)'));
  assert(isequal(eegSpec, megSpec));
  close(gcf);

  locs(4).type = 'eeg';
  for option = {'plotchan', 'plotchans'}
    figure('visible', 'off');
    spectopo(EEG.data(1:4,:), EEG.pnts, EEG.srate, 'chanlocs', locs, 'verbose', 'off', option{1}, 1);
    label = get(get(gca, 'ylabel'), 'string');
    if strcmp(option{1}, 'plotchan')
      assert(strcmp(label, 'Log Power Spectral Density 10*log_{10}(unit^{2}/Hz)'));
    else
      assert(strcmp(label, 'Log Power Spectral Density 10*log_{10}(T^{2}/Hz)'));
    end
    close(gcf);
  end

  EEG.chanlocs(1).type = 'megmag';
  EEG.chanlocs(1).unit = 'T';
  EEG = eeg_checkset(EEG);
  pop_prop(EEG, 1, 1, NaN);
  labels = arrayfun(@(ax) get(get(ax, 'ylabel'), 'string'), findall(gcf, 'type', 'axes'), 'UniformOutput', false);
  close(gcf);
  assert(any(strcmp(labels, 'Power 10*log_{10}(T^{2}/Hz)')));

  % The first channel is a gradiometer, excluded from the magnetometer ICA.
  EEG = pop_select(EEG, 'channel', 1:9);
  EEG.chanlocs(1).type = 'megplanar';
  EEG.chanlocs(1).unit = 'T/m';
  [EEG.chanlocs(2:9).type] = deal('megmag');
  [EEG.chanlocs(2:9).unit] = deal('T');
  EEG = eeg_checkset(EEG);
  EEG = pop_runica(EEG, 'icatype', 'jader', 'chanind', 2:9);
  for plotchan = [1 0] % first ICA input and RMS across ICA inputs
    figure('visible', 'off');
    pop_spectopo(EEG, 0, [0 9000], 'EEG', 'freq', 10, 'plotchan', plotchan);
    labels = arrayfun(@(ax) get(get(ax, 'ylabel'), 'string'), findall(gcf, 'type', 'axes'), 'UniformOutput', false);
    close(gcf);
    assert(any(strcmp(labels, 'Log Power Spectral Density 10*log_{10}(T^{2}/Hz)')));
  end
end
