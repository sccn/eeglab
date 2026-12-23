% Exercise the STUDY plotting path with the epoched ICA sample in MATLAB.
if ~exist('OCTAVE_VERSION', 'builtin')
  % Limit the number of spectra computed by the slower fallback without PWELCH.
  EEGep = pop_select(EEGep, 'trial', 1:3);
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  ALLEEG = pop_saveset(EEGep, 'filename', 'S01.set', 'filepath', folder);
  ALLEEG(2) = pop_saveset(EEGep, 'filename', 'S02.set', 'filepath', folder);
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'units', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}});
  STUDY.filepath = folder;

  channels = {'Cz', 'Pz', 'Fz'};
  modes = {'psd', 'fft'};
  if license('checkout', 'Signal_Toolbox') && exist('pwelch', 'file')
    psdLabel = 'Log Power Spectral Density 10*log_{10}(\muV^{2}/Hz)';
    psdRmsLabel = 'RMS(10*log_{10}(\muV^{2}/Hz))';
  else
    psdLabel = 'Spectrum (dB)';
    psdRmsLabel = 'RMS of spectrum (dB)';
  end
  for k = 1:length(modes)
    STUDY.cache = [];
    STUDY = std_precomp(STUDY, ALLEEG, {}, 'spec', 'on', 'recompute', 'on', ...
      'specparams', {'specmode', modes{k}});
    % Exclude DC from the plot even when it is present in the file.
    bandStudy = pop_specparams(STUDY, 'freqrange', [5 20]);
    std_specplot(bandStudy, ALLEEG, 'channels', {'Cz'});
    labels{k} = get(get(gca, 'ylabel'), 'string');
    close all

    [~, spectra] = std_readdata(STUDY, ALLEEG, 'datatype', 'spec', 'channels', channels);
    rmsStudy = pop_specparams(STUDY, 'averagechan', 'rms');
    [~, rmsData] = std_specplot(rmsStudy, ALLEEG, 'channels', channels);
    rmsLabels{k} = get(get(gca, 'ylabel'), 'string');
    close all
    assert(isequal(rmsData{1}, squeeze(sqrt(mean(spectra{1}.^2, 2)))));

    if strcmp(modes{k}, 'psd')
      centered = pop_specparams(STUDY, 'subtractsubjectmean', 'on');
      [~, deviations] = std_specplot(centered, ALLEEG, 'channels', {'Cz'});
      deviationLabel = get(get(gca, 'ylabel'), 'string');
      close all
      assert(all(deviations{1}(:) == 0)); % one condition equals its subject mean

      mapStudy = pop_specparams(STUDY, 'averagechan', 'off', 'topofreq', 10);
      std_specplot(mapStudy, ALLEEG, 'channels', {EEGep.chanlocs.labels});
      titles = arrayfun(@(ax) get(get(ax, 'title'), 'string'), findall(gcf, 'type', 'axes'), 'UniformOutput', false);
      titles = titles(~cellfun(@isempty, titles));
      close all
    end
  end

  STUDY.cache = [];
  STUDY = std_precomp(STUDY, ALLEEG, 'components', 'spec', 'on', 'recompute', 'on', ...
    'specparams', {'specmode', 'psd'});
  STUDY = std_createclust(STUDY, ALLEEG, 'clusterind', mod(0:length(STUDY.cluster(1).comps)-1, 2), 'algorithm', {'manual'});
  std_specplot(STUDY, ALLEEG, 'clusters', [2 3]);
  clusterLabels = arrayfun(@(ax) get(get(ax, 'ylabel'), 'string'), findall(gcf, 'type', 'axes'), 'UniformOutput', false);
  close all

  STUDY.cache = [];
  STUDY = std_precomp(STUDY, ALLEEG, {}, 'erp', 'on', 'recompute', 'on');
  std_erpplot(pop_erpparams(STUDY, 'averagechan', 'rms'), ALLEEG, 'channels', channels);
  erpLabel = get(get(gca, 'ylabel'), 'string');
  close all

  assert(strcmp(labels{1}, psdLabel));
  assert(strcmp(labels{2}, 'Log Power 10*log_{10}(\muV^{2})'));
  assert(strcmp(rmsLabels{1}, psdRmsLabel));
  assert(strcmp(rmsLabels{2}, 'RMS(10*log_{10}(\muV^{2}))'));
  assert(strcmp(deviationLabel, 'Deviation from subject mean (dB)'));
  assert(isequal(titles, {'Spectrum - 10Hz'}));
  assert(nnz(strcmp(clusterLabels, psdLabel)) == 2);
  assert(strcmp(erpLabel, 'Potential (RMS \muV)'));
end
