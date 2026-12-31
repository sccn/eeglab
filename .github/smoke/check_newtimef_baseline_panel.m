% Check the left spectrum separately from the ERSP title and bottom panel.
if ~exist('OCTAVE_VERSION', 'builtin')
  dat = double(EEGep.data(1,:,:));
  args = {EEGep.pnts, [EEGep.xmin EEGep.xmax]*1000, EEGep.srate, [3 0.5], ...
    'plotitc', 'off', 'verbose', 'off'};
  logLabel = {'10*log10', '(\muV^{2})'};
  ratioLabel = {'power', 'ratio'};
  absUnit = newtimefpowerunit(struct('scale', 'abs'));
  fullRatio = 1.06363874297;
  fullDB = 10*log10(fullRatio);
  % Options, spectrum label, powbase(5) from develop, ERSP unit.
  cases = {
    {},                                      logLabel, 30.4559508633, 'dB'
    {'baseline', [-500 0]},                  logLabel, 30.1263737687, 'dB'
    {'scale', 'abs'},                        '\muV^{2}', 1110.69568928, absUnit
    {'basenorm', 'on'},                      '\muV^{2}', 1110.69568928, 'std.'
    {'trialbase', 'on'},                     ratioLabel, 1, 'dB'
    {'trialbase', 'full'},                   'dB', fullDB, 'dB'
    {'trialbase', 'full', 'scale', 'abs'},    ratioLabel, fullRatio, absUnit
    {'trialbase', 'full', 'basenorm', 'on'}, 'std.', 0.00556043687513, 'std.'
    {'baseline', NaN},                       '', 1011.47858365, ''
    {'baseline', NaN, 'scale', 'abs'},       '', 1011.47858365, ''
    {'trialbase', 'on', 'powbase', []},      '\muV^{2}', [], 'dB'
    {'trialbase', 'full', 'powbase', []},    'dB', fullDB, 'dB'
  };
  for k = 1:size(cases, 1)
    extra = cases{k, 1};
    figure('Units', 'pixels', 'Position', [100 100 560 420]);
    [~, ~, powbase] = newtimef(dat, args{:}, extra{:});
    if k == 1
      cases{11, 1}{end} = powbase;
      cases{11, 3} = 10.^(powbase(5)/10);
    elseif k == 6
      cases{12, 1}{end} = powbase;
      % Before #1196 the log call plots a ratio and exponentiates it on reuse.
      if abs(powbase(5) - fullRatio) <= 1e-6 * fullRatio
        cases(6, 2:3) = {ratioLabel, fullRatio};
        cases(12, 2:3) = {ratioLabel, 10.^(fullRatio/10)};
      end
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
  check_enlarged_spectrum(left);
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
    check_enlarged_spectrum(left(k));
  end
  close all

  % A two-condition plot must use the same units as the individual calls.
  newtimef({dat, double(EEGep.data(2,:,:))}, args{:}, 'trialbase', 'full');
  ax = findall(gcf, 'Type', 'axes');
  left = ax(arrayfun(@(a) strcmp(a.XLabel.String, 'Frequency (Hz)'), ax));
  assert(numel(left) == 3);
  for k = 1:3
    assert(isequal(left(k).YLabel.String(:), cases{6, 2}(:)));
  end
  close all
end

function check_enlarged_spectrum(panel)
  % Run the callback installed on the plotted spectrum, as a click would.
  axes(panel);
  trace = findobj(panel, 'Type', 'line');
  eval(trace.ButtonDownFcn);
  enlarged = gca;
  assert(enlarged ~= panel);
  label = enlarged.YLabel;
  assert(strcmp(label.String, strjoin(cellstr(panel.YLabel.String), ' ')), ...
    'The enlarged spectrum unit should fit on one line below the ticks');
  label.Units = 'normalized';
  pos = enlarged.Position;
  bounds = label.Extent;
  assert(pos(2) + pos(4)*bounds(2) >= 0, 'Enlarged spectrum unit falls below the window');
  close(gcf);
end
