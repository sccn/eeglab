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

  % A condition with one trial must keep its trial dimension. S01 has one
  % trial in condition B, S02 has one then two.
  for lastTrials = {{5 5} {5 4:5}}
    for s = 1:2
      for e = 1:length(ALLEEG(s).event)
        ALLEEG(s).event(e).cond = fastif(ismember(ALLEEG(s).event(e).epoch, lastTrials{1}{s}), 'B', 'A');
      end
    end
    S = std_maketrialinfo(STUDY, ALLEEG);
    S = std_makedesign(S, ALLEEG, 1, 'variable1', 'cond', 'values1', {'A' 'B'}, 'subjselect', {'S01' 'S02'});
    S = std_precomp(S, ALLEEG, {}, 'spec', 'on', 'recompute', 'on', 'specparams', fftParams);
    [~, trials] = std_readdata(S, ALLEEG, 'datatype', 'spec', 'channels', channels, 'singletrials', 'on');
    saved = load('-mat', fullfile(folder, 'S01.datspec')); % both subjects hold the same epochs
    trialsB = [lastTrials{1}{:}];
    assert(isequal(size(trials{2}), [length(freqs) length(channels) length(trialsB)]));
    for c = 1:length(channels)
      coef = saved.(sprintf('chan%d', find(strcmpi(saved.labels, channels{c}))));
      expected = 10*log10(abs(coef(:, trialsB)).^2);
      assert(max(max(abs(squeeze(trials{2}(:, c, :)) - expected))) < tol);
    end

    S = std_precomp(S, ALLEEG, 'components', 'spec', 'on', 'recompute', 'on', 'specparams', fftParams);
    [~, trials] = std_readdata(S, ALLEEG, 'datatype', 'spec', 'clusters', 1, 'singletrials', 'on');
    saved = load('-mat', fullfile(folder, 'S01.icaspec'));
    expected = [];
    for c = 1:length(S.cluster(1).comps)
      coef = saved.(sprintf('comp%d', S.cluster(1).comps(c)));
      expected = [expected 10*log10(abs(coef(:, lastTrials{1}{S.cluster(1).sets(1, c)})).^2)]; %#ok<AGROW>
    end
    assert(isequal(size(trials{2}), size(expected)) && max(abs(trials{2}(:) - expected(:))) < tol);
  end
end
