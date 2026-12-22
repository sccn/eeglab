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

  modes = {'psd', 'fft'};
  for k = 1:length(modes)
    STUDY.cache = [];
    STUDY = std_precomp(STUDY, ALLEEG, {}, 'spec', 'on', 'recompute', 'on', ...
      'specparams', {'specmode', modes{k}});
    std_specplot(STUDY, ALLEEG, 'channels', {'Cz'});
    labels{k} = get(get(gca, 'ylabel'), 'string');
    close all
    if strcmp(modes{k}, 'psd')
      rmsStudy = pop_specparams(STUDY, 'averagechan', 'rms');
      std_specplot(rmsStudy, ALLEEG, 'channels', {'Cz', 'Pz', 'Fz'});
      rmsLabel = get(get(gca, 'ylabel'), 'string');
      close all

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

  assert(strcmp(labels{1}, 'Log Power Spectral Density 10*log_{10}(\muV^{2}/Hz)'));
  assert(strcmp(labels{2}, 'Log Power 10*log_{10}(\muV^{2})'));
  assert(contains(rmsLabel, 'RMS') && contains(rmsLabel, '/Hz'));
  assert(isequal(titles, {'Spectrum - 10Hz'}));
  assert(nnz(contains(clusterLabels, '/Hz')) == 2);
end
