% Check the left spectrum separately from the ERSP title and bottom panel.
if ~exist('OCTAVE_VERSION', 'builtin')
  dat = double(EEGep.data(1,:,:));
  args = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, [3 0.5], ...
    'plotitc', 'off', 'verbose', 'off'};
  logLabel = {'10*log10', '(\muV^{2})'};
  ratioLabel = {'power', 'ratio'};
  % Options, spectrum label, powbase(5) from develop, ERSP unit.
  cases = {
    {},                                      logLabel, 30.4559508633, 'dB'
    {'baseline', [-500 0]},                  logLabel, 30.1263737687, 'dB'
    {'scale', 'abs'},                        '\muV^{2}', 1110.69568928, '% of baseline'
    {'basenorm', 'on'},                      '\muV^{2}', 1110.69568928, 'std.'
    {'trialbase', 'on'},                     ratioLabel, 1, 'dB'
    {'trialbase', 'full'},                   ratioLabel, 1.06363874297, 'dB'
    {'trialbase', 'full', 'scale', 'abs'},    ratioLabel, 1.06363874297, '% of baseline'
    {'trialbase', 'full', 'basenorm', 'on'}, 'std.', 0.00556043687513, 'std.'
    {'baseline', NaN},                       '', 1011.47858365, ''
    {'baseline', NaN, 'scale', 'abs'},       '', 1011.47858365, ''
    {'trialbase', 'on', 'powbase', []},      '\muV^{2}', [], 'dB'
  };
  for k = 1:size(cases, 1)
    extra = cases{k, 1};
    figure('Units', 'pixels', 'Position', [100 100 560 420]);
    [~, ~, powbase] = newtimef(dat, args{:}, extra{:});
    if k == 1
      % Supply the default log spectrum to the last case as an external baseline.
      cases{end, 1}{end} = powbase;
      cases{end, 3} = 10.^(powbase(5)/10);
    end

    ax = findall(gcf, 'Type', 'axes');
    left = ax(arrayfun(@(a) strcmp(a.XLabel.String, 'Frequency (Hz)'), ax));
    bottom = ax(arrayfun(@(a) strcmp(a.XLabel.String, 'Time (ms)') && strcmp(a.YAxisLocation, 'right'), ax));
    imageAxes = ax(arrayfun(@(a) startsWith(a.Title.String, 'ERSP('), ax));
    assert(isscalar(left) && isscalar(bottom) && isscalar(imageAxes));
    curve = get(findobj(left, 'Type', 'line'), 'YData');
    label = left.YLabel.String;
    left.YLabel.Units = 'normalized';
    bounds = left.YLabel.Extent;
    bottomLabel = bottom.YLabel.String;
    erspTitle = imageAxes.Title.String;
    close all

    expected = cases{k, 3};
    assert(abs(powbase(5) - expected) <= 1e-6 * abs(expected), 'Unexpected baseline in case %d', k);
    if isempty(cases{k, 2})
      assert(all(curve(:) == 0));
    else
      assert(isequal(curve(:), powbase(:)));
      assert(strcmp(bottomLabel, cases{k, 4}));
      assert(strcmp(erspTitle, ['ERSP(' cases{k, 4} ')']));
    end
    assert(isequal(label(:), cases{k, 2}(:)), 'Unexpected spectrum label in case %d', k);
    assert(bounds(1) + bounds(3) <= 1, 'Spectrum label overlaps the bottom panel in case %d', k);
  end

  % The menu draws a scalp map just below the ERSP traces.
  figure('Units', 'pixels', 'Position', [100 100 420 315]);
  newtimef(dat, args{1:4}, 'verbose', 'off', 'topovec', 1, ...
    'elocs', EEGep.chanlocs, 'chaninfo', EEGep.chaninfo);
  ax = findall(gcf, 'Type', 'axes');
  left = ax(arrayfun(@(a) strcmp(a.XLabel.String, 'Frequency (Hz)') && ~strcmp(a.YLabel.String, 'ERP'), ax));
  assert(isscalar(left));
  label = left.YLabel;
  label.Units = 'pixels';
  bounds = label.Extent;
  panel = getpixelposition(left);
  scalp = ax(arrayfun(@(a) strcmp(a.Visible, 'off') && ~isempty(findobj(a, 'Type', 'line')), ax));
  assert(isscalar(scalp));
  map = getpixelposition(scalp);
  % The head is square and centered in the map axes. Check the highest drawn point.
  lines = findobj(scalp, 'Type', 'line');
  tip = max(arrayfun(@(line) max(line.YData(:)), lines));
  side = min(map(3:4));
  headTop = map(2) + (map(4) - side)/2 + side*(tip - scalp.YLim(1))/diff(scalp.YLim);
  assert(panel(2) + bounds(2) - 1 >= headTop, 'Spectrum label overlaps the scalp map');
  assert(bounds(1) + bounds(3) <= panel(3) + 1, 'Spectrum label overlaps the ERSP traces');
  assert(strcmp(label.String, strjoin(logLabel, ' ')));
  close all

  % Two conditions share the figure with their difference.
  figure('Units', 'pixels', 'Position', [100 100 560 420]);
  newtimef({dat, double(EEGep.data(2,:,:))}, args{:}, 'newfig', 'off');
  ax = findall(gcf, 'Type', 'axes');
  left = ax(arrayfun(@(a) strcmp(a.XLabel.String, 'Frequency (Hz)'), ax));
  assert(numel(left) == 3);
  for k = 1:3
    label = left(k).YLabel;
    assert(isequal(label.String(:), logLabel(:)));
    label.Units = 'pixels';
    bounds = label.Extent;
    panel = getpixelposition(left(k));
    assert(bounds(1) + bounds(3) <= panel(3) + 1, 'Spectrum label overlaps traces in panel %d', k);
  end
  close all
end
