% Both parameter dialogs store the setting, including for older STUDYs.
STUDY = std_editset([], EEGep, 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'}});
for kind = {'erp' 'spec'}
  field = [kind{1} 'params'];
  setparams = str2func(['pop_' field]);
  S = setparams(STUDY, 'default');
  assert(strcmp(S.etc.(field).plotstderr, 'off'));
  S = setparams(S, 'plotstderr', 'on');
  assert(strcmp(S.etc.(field).plotstderr, 'on'));
end

if exist('OCTAVE_VERSION', 'builtin') && isempty(available_graphics_toolkits())
  return
end

% Two conditions with four subject averages of ten recorded epochs each.
cz = find(strcmpi({EEGep.chanlocs.labels}, 'Cz'));
blocks = reshape(EEGep.data(cz, :, 1:80), EEGep.pnts, 10, 8);
traces = reshape(mean(blocks, 2), EEGep.pnts, 8);
data = {traces(:, 1:4); traces(:, 5:8)};
means = [mean(data{1}, 2) mean(data{2}, 2)];
for subjects = {'off' 'on'}
  std_plotcurve(EEGep.times, data, 'plotstderr', 'on', 'plotsubjects', subjects{1});
  ax = findobj(gcf, 'type', 'axes');
  assert(numel(ax) == 2);
  for k = 1:2
    pos = get(ax(k), 'position');
    c = 1 + (pos(1) > 0.5);
    lines = findobj(ax(k), 'type', 'line');
    assert(numel(lines) == 1 + 4 * strcmp(subjects{1}, 'on'));
    band = findobj(ax(k), 'type', 'patch');
    assert(numel(band) == 1);
    vertices = get(band, 'vertices');
    se = std(double(data{c}), [], 2) / sqrt(4);
    mu = mean(double(data{c}), 2);
    expected = [mu - se; flipud(mu + se)];
    assert(max(abs(vertices(:, 2) - expected)) < 1e-4);
    limits = get(ax(k), 'ylim');
    assert(limits(1) <= min(expected) + 1e-4 && limits(2) >= max(expected) - 1e-4);
  end
  close(gcf);
end

std_plotcurve(EEGep.times, data, 'plotstderr', 'off');
assert(isempty(findobj(gcf, 'type', 'patch')));
for ax = findobj(gcf, 'type', 'axes')'
  assert(max(abs(get(ax, 'ylim') - [min(means(:)) max(means(:))])) < 1e-4);
end
close(gcf);

% Both factors share one panel. Only matched group sizes support shading.
labels = {'A1' 'A2' 'B1' 'B2'};
for last = [3 4]
  grouped = {data{1}(:, 1:2) data{1}(:, 3:last); data{2}(:, 1:2) data{2}(:, 3:last)};
  std_plotcurve(EEGep.times, grouped, 'plotconditions', 'together', ...
    'plotgroups', 'together', 'legend', labels, 'plotstderr', 'on');
  drawnow;
  assert(numel(findobj(gca, 'type', 'line')) == 4);
  assert(numel(findobj(gca, 'type', 'patch')) == 4 * (last == 4));
  if exist('OCTAVE_VERSION', 'builtin')
    key = findobj(gcf, 'tag', 'legend');
  else
    key = findobj(gcf, 'type', 'legend');
  end
  entries = get(key, 'string');
  assert(isequal(entries(:), labels(:)));
  close(gcf);
end

% Use the final band after filtering or subtracting paired conditions.
std_plotcurve(EEGep.times, data(1), 'plotstderr', 'on', 'filter', 20);
vertices = get(findobj(gcf, 'type', 'patch'), 'vertices');
limits = get(gca, 'ylim');
assert(limits(1) <= min(vertices(:, 2)) && limits(2) >= max(vertices(:, 2)));
close(gcf);

for n = [4 2]
  paired = {data{1}(:, 1:n); data{2}(:, 1:n)};
  mode = fastif(n == 2, 'diffnocurve', 'diff');
  std_plotcurve(EEGep.times, paired, 'plotconditions', 'together', ...
    'plotdiff', 'on', 'plotstderr', mode, 'legend', {'A' 'B'});
  band = findobj(gcf, 'type', 'patch');
  assert(numel(band) == 1);
  vertices = get(band, 'vertices');
  delta = double(paired{2}) - double(paired{1});
  mu = mean(delta, 2);
  se = std(delta, [], 2) / sqrt(n);
  assert(max(abs(vertices(:, 2) - [mu - se; flipud(mu + se)])) < 1e-4);
  limits = get(get(band, 'parent'), 'ylim');
  assert(limits(1) <= min(vertices(:, 2)) && limits(2) >= max(vertices(:, 2)));
  if n == 2, assert(isempty(findobj(gcf, 'type', 'line'))); end
  close(gcf);
end

% std_savedat uses datetime, which Octave lacks.
if exist('OCTAVE_VERSION', 'builtin')
  return
end

% Exercise both plotting entry points with precomputed channel data.
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
commands = cell(1, 4);
for k = 1:4
  name = sprintf('S%02d', k);
  subset = pop_select(EEGep, 'trial', (k-1)*20 + (1:20));
  pop_saveset(subset, 'filename', [name '.set'], 'filepath', folder);
  commands{k} = {'index' k 'load' fullfile(folder, [name '.set']) 'subject' name 'comps' 1:3};
end
[STUDY, ALLEEG] = std_editset([], [], 'commands', commands, 'updatedat', 'off');
[STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {}, 'erp', 'on', 'spec', 'on');
[STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', ...
  'erp', 'on', 'spec', 'on', 'scalp', 'on');
for kind = {'erp' 'spec'}
  field = [kind{1} 'params'];
  setparams = str2func(['pop_' field]);
  plotdata = str2func(['std_' kind{1} 'plot']);
  S = setparams(STUDY, 'default');
  S = plotdata(S, ALLEEG, 'channels', {'Cz'}, 'plotstderr', 'on');
  assert(strcmp(S.etc.(field).plotstderr, 'off'));
  band = findobj(gcf, 'type', 'patch');
  assert(numel(band) == 1);
  vertices = get(band, 'vertices');
  close(gcf);
  S = setparams(S, 'plotstderr', 'on');
  S = plotdata(S, ALLEEG, 'channels', {'Cz'});
  band = findobj(gcf, 'type', 'patch');
  assert(numel(band) == 1 && isequal(get(band, 'vertices'), vertices));
  close(gcf);
  S = plotdata(S, ALLEEG, 'channels', {'Cz'}, 'plotstderr', 'off');
  assert(isempty(findobj(gcf, 'type', 'patch')));
  assert(strcmp(S.etc.(field).plotstderr, 'on'));
  close(gcf);

  % A scalp array draws no bands and must keep its original scale.
  channels = {'Fz' 'Cz' 'Pz' 'C3' 'C4'};
  plotdata(S, ALLEEG, 'channels', channels, 'plotstderr', 'off');
  limits = get(findobj(gcf, 'type', 'axes'), 'ylim');
  close(gcf);
  plotdata(S, ALLEEG, 'channels', channels);
  assert(isempty(findobj(gcf, 'type', 'patch')));
  assert(isequal(get(findobj(gcf, 'type', 'axes'), 'ylim'), limits));
  close(gcf);

  % Component traces install callbacks on axes containing lines and a band.
  for subjects = {'off' 'on'}
    plotdata(S, ALLEEG, 'clusters', 1, 'plotstderr', 'on', 'plotsubjects', subjects{1});
    assert(numel(findobj(gcf, 'type', 'patch')) == 1);
    assert(numel(findobj(gcf, 'type', 'line')) == 1 + 3 * strcmp(subjects{1}, 'on'));
    close(gcf);
  end
end
clear cleanup
