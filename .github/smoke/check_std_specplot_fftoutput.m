% Complex FFT files should plot like power averaged over trials and then logged.
if ~exist('OCTAVE_VERSION', 'builtin')
  EEGep = pop_select(EEGep, 'trial', 1:5);
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  ALLEEG = pop_saveset(EEGep, 'filename', 'S01.set', 'filepath', folder);
  ALLEEG(2) = pop_saveset(EEGep, 'filename', 'S02.set', 'filepath', folder);
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'fftoutput', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
  STUDY.filepath = folder;

  tol = 1e-3; % dB, spectra are saved in single precision
  channels = {'Cz', 'Pz', 'Fz'};
  STUDY = std_precomp(STUDY, ALLEEG, {}, 'spec', 'on', 'recompute', 'on', ...
    'specparams', {'specmode', 'fft', 'logtrials', 'off'});
  [~, ref] = std_readdata(STUDY, ALLEEG, 'datatype', 'spec', 'channels', channels);
  [~, refTrials] = std_readdata(STUDY, ALLEEG, 'datatype', 'spec', 'channels', channels, 'singletrials', 'on');

  fftParams = {'specmode', 'fft', 'output', 'fft'};
  STUDY = std_precomp(STUDY, ALLEEG, {}, 'spec', 'on', 'recompute', 'on', 'specparams', fftParams);
  saved = load('-mat', fullfile(folder, 'S01.datspec'));
  assert(~isreal(saved.chan1) && strcmp(saved.datatype, 'SPECTRUMFFT'));
  [~, dat, freqs] = std_readdata(STUDY, ALLEEG, 'datatype', 'spec', 'channels', channels);
  [~, datTrials] = std_readdata(STUDY, ALLEEG, 'datatype', 'spec', 'channels', channels, 'singletrials', 'on');
  assert(isreal(dat{1}) && max(abs(dat{1}(:) - ref{1}(:))) < tol);
  assert(isreal(datTrials{1}) && max(abs(datTrials{1}(:) - refTrials{1}(:))) < tol);

  label = 'Log Power 10*log_{10}(\muV^{2})';
  [~, plotted] = std_specplot(STUDY, ALLEEG, 'channels', {'Cz'});
  curves = findobj(gca, 'type', 'line');
  drawn = get(curves(end), 'YData');
  assert(isreal(plotted{1}) && strcmp(get(get(gca, 'ylabel'), 'string'), label));
  assert(max(abs(drawn(:) - mean(plotted{1}, 2))) < tol);
  close all

  [~, rmsData] = std_specplot(pop_specparams(STUDY, 'averagechan', 'rms'), ALLEEG, 'channels', channels);
  expected = squeeze(sqrt(mean(dat{1}.^2, 2)));
  assert(isreal(rmsData{1}) && max(abs(rmsData{1}(:) - expected(:))) < tol);
  close all

  allChannels = {EEGep.chanlocs.labels};
  [~, spectra] = std_readdata(STUDY, ALLEEG, 'datatype', 'spec', 'channels', allChannels);
  [~, bin] = min(abs(freqs - 10));
  values = mean(spectra{1}(bin,:,:), 3);
  mapStudy = pop_specparams(STUDY, 'averagechan', 'off', 'topofreq', 10);
  std_specplot(mapStudy, ALLEEG, 'channels', allChannels);
  axesList = findall(gcf, 'type', 'axes');
  map = axesList(arrayfun(@(ax) strcmp(get(get(ax, 'title'), 'string'), 'Spectrum - 10Hz'), axesList));
  assert(isscalar(map) && max(abs(clim(map) - [min(values) max(values)])) < tol);
  close all

  STUDY = std_precomp(STUDY, ALLEEG, 'components', 'spec', 'on', 'recompute', 'on', 'specparams', fftParams);
  STUDY = std_createclust(STUDY, ALLEEG, 'clusterind', mod(0:length(STUDY.cluster(1).comps)-1, 2), 'algorithm', {'manual'});
  [~, comp] = std_specplot(STUDY, ALLEEG, 'clusters', 2);
  assert(isreal(comp{1}) && strcmp(get(get(gca, 'ylabel'), 'string'), label));
  close all
end
