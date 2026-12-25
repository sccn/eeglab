% Verify std_plottf maskdata for group and condition statistics, main and marginal effects, 3D/4D layouts, plottopo, empty masks, and NaNs.
if exist('OCTAVE_VERSION', 'builtin') && isempty(available_graphics_toolkits())
  return
end

t = linspace(0, 900, 30);
f = 1:20;
A = zeros(20, 30);
A(8:13, 10:20) = 1;
B = zeros(20, 30);
B(2:4, 3:6) = 1;
Z = zeros(20, 30);
titles = {'c1g1' 'c1g2' 'c1s'; 'c2g1' 'c2g2' 'c2s'; 'g1s' 'g2s' 'int'};
common = {'threshold', 0.05, 'maskdata', 'on', 'freqscale', 'linear', 'titles', titles};

cases = {
  {'caxis', [-1 1], 'groupstats', {A B}, 'effect', 'marginal'}, {A A; B B}
  {'caxis', [-1 1], 'condstats',  {A B}, 'effect', 'marginal'}, {A B; A B}
  {'caxis', [-1 1], 'groupstats', {A A}, 'interstats', {Z B Z}, 'effect', 'main'}, {B B; B B}
  {'caxis', [-1 1], 'condstats',  {A A}, 'interstats', {B Z Z}, 'effect', 'main'}, {B B; B B}
};

layouts = {[20 30 10], [20 30 1 10]};
for s = 1:numel(layouts)
  data = repmat({ones(layouts{s})}, 2, 2);
  for k = 1:size(cases, 1)
    args = cases{k, 1};
    expected = cases{k, 2};
    std_plottf(t, f, data, common{:}, args{:});
    allImgs = findobj(gcf, 'type', 'image');
    imgs = allImgs(arrayfun(@(h) isequal(size(get(h, 'cdata')), [20 30]), allImgs));
    assert(numel(imgs) == 4, 'Expected 4 images in case %d (layout %d), got %d', k, s, numel(imgs));
    seen = false(2, 2);
    for m = 1:numel(imgs)
      cdata = get(imgs(m), 'cdata');
      ttl = get(get(get(imgs(m), 'parent'), 'title'), 'string');
      [r, c] = find(strcmp(titles(1:2, 1:2), ttl));
      assert(numel(r) == 1, 'Unexpected panel title %s', ttl);
      seen(r, c) = true;
      assert(isequal(cdata ~= 0, expected{r, c} ~= 0), 'Mask mismatch in case %d (layout %d) panel %s', k, s, ttl);
      assert(all(cdata(expected{r, c} ~= 0) == 1));
    end
    assert(all(seen(:)));
    close(gcf);
  end
end

% Two channels with plottopo on: channel 1 uses mask A (66), channel 2 uses mask B (12).
data2 = repmat({ones(20, 30, 2, 10)}, 2, 2);
chanlocs = struct('labels', {'A', 'B'});
ab = cat(3, A, B);
std_plottf(t, f, data2, common{:}, 'caxis', [-1 1], 'groupstats', {ab ab}, ...
  'plottopo', 'on', 'chanlocs', chanlocs);
allImgs = findobj(gcf, 'type', 'image');
imgs = allImgs(arrayfun(@(h) isequal(size(get(h, 'cdata')), [20 30]), allImgs));
assert(numel(imgs) == 8, 'Expected 8 images for two channels, got %d', numel(imgs));
for r = 1:2
  for c = 1:2
    panelImgs = [];
    panelX = [];
    for m = 1:numel(imgs)
      pos = get(get(imgs(m), 'parent'), 'position');
      pr = 1 + (pos(1) >= 0.5);
      pc = 1 + (pos(2) < 0.5);
      if pr == r && pc == c
        panelImgs(end+1) = imgs(m); %#ok<SAGROW>
        panelX(end+1) = pos(1); %#ok<SAGROW>
      end
    end
    assert(numel(panelImgs) == 2, 'Expected 2 channel images in panel (%d,%d)', r, c);
    [~, ord] = sort(panelX);
    c1 = get(panelImgs(ord(1)), 'cdata');
    c2 = get(panelImgs(ord(2)), 'cdata');
    assert(isequal(c1 ~= 0, A ~= 0) && all(c1(A ~= 0) == 1));
    assert(isequal(c2 ~= 0, B ~= 0) && all(c2(B ~= 0) == 1));
  end
end
close(gcf);

% Empty mask Z with automatic color limits (no caxis).
data4 = repmat({ones(20, 30, 1, 10)}, 2, 2);
std_plottf(t, f, data4, common{:}, 'groupstats', {Z Z});
allImgs = findobj(gcf, 'type', 'image');
imgs = allImgs(arrayfun(@(h) isequal(size(get(h, 'cdata')), [20 30]), allImgs));
assert(numel(imgs) == 4);
for m = 1:numel(imgs)
  cdata = get(imgs(m), 'cdata');
  assert(isequal(cdata ~= 0, Z ~= 0));
  assert(isequal(get(get(imgs(m), 'parent'), 'clim'), [-1 1]));
end
close(gcf);

% NaN at a non-significant point of each cell is zeroed without leaving NaN.
cellNan = ones(20, 30, 1, 10);
cellNan(1, 2, 1, :) = NaN;
dataNan = repmat({cellNan}, 2, 2);
std_plottf(t, f, dataNan, common{:}, 'caxis', [-1 1], 'groupstats', {A A});
allImgs = findobj(gcf, 'type', 'image');
imgs = allImgs(arrayfun(@(h) isequal(size(get(h, 'cdata')), [20 30]), allImgs));
assert(numel(imgs) == 4);
for m = 1:numel(imgs)
  cdata = get(imgs(m), 'cdata');
  assert(~any(isnan(cdata(:))));
  assert(isequal(cdata ~= 0, A ~= 0) && all(cdata(A ~= 0) == 1));
end
close(gcf);

% End-to-end STUDY ERSP masking on recorded epochs in MATLAB.
if ~exist('OCTAVE_VERSION', 'builtin')
  if ~exist('EEGep', 'var')
    EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
  end
  cz = pop_select(EEGep, 'channel', {'Cz'});
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  commands = {};
  ALLEEG = [];
  idx = 0;
  condNames = {'c1', 'c2'};
  for s = 1:6
    grp = sprintf('g%d', 1 + (s > 3));
    subj = sprintf('S%02d', s);
    for c = 1:2
      idx = idx + 1;
      sub = pop_select(cz, 'trial', (idx-1)*6 + (1:6));
      fname = sprintf('%s_%s.set', subj, condNames{c});
      saved = pop_saveset(sub, 'filename', fname, 'filepath', folder);
      if isempty(ALLEEG), ALLEEG = saved; else ALLEEG(idx) = saved; end
      commands{idx} = {'index' idx 'subject' subj 'condition' condNames{c} 'group' grp}; %#ok<SAGROW>
    end
  end
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'maskdata', 'updatedat', 'off', 'commands', commands);
  STUDY.filepath = folder;
  STUDY = std_makedesign(STUDY, ALLEEG, 1, 'name', 'D1', ...
    'variable1', 'condition', 'values1', condNames, 'vartype1', 'categorical', ...
    'variable2', 'group', 'values2', {'g1', 'g2'}, 'vartype2', 'categorical');
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {}, 'savetrials', 'on', 'recompute', 'on', ...
    'interp', 'off', 'ersp', 'on', 'itc', 'off', ...
    'erspparams', {'cycles', [3 0.5], 'nfreqs', 15, 'ntimesout', 30});

  effects = {'marginal', 'main'};
  for sk = 1:2
    for ef = 1:2
      if sk == 1
        S0 = pop_statparams(STUDY, 'groupstats', 'on', 'condstats', 'off', ...
          'effect', effects{ef}, 'method', 'param', 'alpha', 0.1);
      else
        S0 = pop_statparams(STUDY, 'groupstats', 'off', 'condstats', 'on', ...
          'effect', effects{ef}, 'method', 'param', 'alpha', 0.1);
      end
      Soff = pop_erspparams(S0, 'maskdata', 'off');
      [~, ~, ~, ~, pgroup, pcond, pinter] = std_erspplot(Soff, ALLEEG, 'channels', {'Cz'});
      offImgs = findobj(gcf, 'type', 'image');
      offImgs = offImgs(arrayfun(@(h) isequal(size(get(h, 'cdata')), [15 30]), offImgs));
      offTitles = arrayfun(@(h) get(get(get(h, 'parent'), 'title'), 'string'), offImgs, 'UniformOutput', false);
      offData = arrayfun(@(h) get(h, 'cdata'), offImgs, 'UniformOutput', false);
      close(gcf);

      Son = pop_erspparams(S0, 'maskdata', 'on');
      std_erspplot(Son, ALLEEG, 'channels', {'Cz'});
      onImgs = findobj(gcf, 'type', 'image');
      onImgs = onImgs(arrayfun(@(h) isequal(size(get(h, 'cdata')), [15 30]), onImgs));
      assert(numel(onImgs) == 4);
      for m = 1:numel(onImgs)
        pos = get(get(onImgs(m), 'parent'), 'position');
        c = 1 + (pos(1) >= 0.5);
        g = 1 + (pos(2) < 0.5);
        if strcmp(effects{ef}, 'main')
          if sk == 1, msk = pinter{2}; else msk = pinter{1}; end
        else
          if sk == 1, msk = pgroup{c}; else msk = pcond{g}; end
        end
        ttl = get(get(get(onImgs(m), 'parent'), 'title'), 'string');
        match = find(strcmp(offTitles, ttl), 1);
        assert(~isempty(match));
        cdataOn = get(onImgs(m), 'cdata');
        cdataOff = offData{match};
        assert(isequal(cdataOn(msk ~= 0), cdataOff(msk ~= 0)));
        assert(all(cdataOn(msk == 0) == 0));
      end
      close(gcf);
    end
  end
  clear cleanup
end
