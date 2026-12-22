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

std_plotcurve(EEGep.times, data, 'plotconditions', 'together', ...
  'plotdiff', 'on', 'plotstderr', 'diffnocurve', 'legend', {'A' 'B'});
assert(numel(findobj(gcf, 'type', 'patch')) == 1);
assert(isempty(findobj(gcf, 'type', 'line')));
close(gcf);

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
  commands{k} = {'index' k 'load' fullfile(folder, [name '.set']) 'subject' name};
end
[STUDY, ALLEEG] = std_editset([], [], 'commands', commands, 'updatedat', 'off');
[STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {}, 'erp', 'on', 'spec', 'on');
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
end
clear cleanup
