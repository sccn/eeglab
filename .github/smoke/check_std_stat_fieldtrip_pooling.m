% FieldTrip main-effect pooling, subject order invariance, missing cells,
% single trials, 3-D inputs, and two-way rejection.
if ~exist('ft_freqstatistics', 'file')
  disp('Skipping FieldTrip pooling check (ft_freqstatistics unavailable)');
  return;
end

a = [1 2 3 4 5 6; 2 1 5 4 3 2];
b = [2 3 6 5 7 8; 3 2 6 2 2 4];
D = {a b; [2 1 3 5 4 6; 4 1 6 6 3 3] [2 4 5 5 8 7; 4 4 6 3 4 4]};

baseArgs = {'mode', 'fieldtrip', 'condstats', 'on', 'groupstats', 'on', ...
  'effect', 'main', 'fieldtripmethod', 'analytic', ...
  'fieldtripmcorrect', 'none', 'fieldtripalpha', NaN};

% 1. Exact analytic p-values across all four pairing combinations.
cases = {
  {'on'  'off'} 0.00187674 0.181149
  {'off' 'on'}  0.200869   0.000660314
  {'on'  'on'}  0.00276496 0.0108199
  {'off' 'off'} 0.111446   0.0492798
};
for k = 1:size(cases, 1)
  paired = cases{k, 1};
  [~, ~, pinter, ~, ~, statsinter] = std_stat(D, baseArgs{:}, 'paired', paired);
  assert(abs(pinter{1}(2) - cases{k, 2}) < 1e-5, ...
    sprintf('Variable 1 mismatch for %s/%s: got %.8f, expected %.8f', paired{:}, pinter{1}(2), cases{k, 2}));
  assert(abs(pinter{2}(1) - cases{k, 3}) < 1e-5, ...
    sprintf('Variable 2 mismatch for %s/%s: got %.8f, expected %.8f', paired{:}, pinter{2}(1), cases{k, 3}));
  assert(isempty(pinter{3}) && isempty(statsinter{3}), 'Interaction slot must remain empty');
end

% 2. Subject order invariance for mixed designs (on/off and mirror off/on).
[~, ~, pOrig, ~, ~, tOrig] = std_stat(D, baseArgs{:}, 'paired', {'on' 'off'});
[~, ~, mOrig] = std_stat(D, baseArgs{:}, 'paired', {'on' 'off'}, 'fieldtripalpha', 0.05);
DrevCol = D;
DrevCol(:, 2) = cellfun(@fliplr, DrevCol(:, 2), 'UniformOutput', false);
[~, ~, pRevCol, ~, ~, tRevCol] = std_stat(DrevCol, baseArgs{:}, 'paired', {'on' 'off'});
[~, ~, mRevCol] = std_stat(DrevCol, baseArgs{:}, 'paired', {'on' 'off'}, 'fieldtripalpha', 0.05);
for s = 1:2
  assert(max(abs(pOrig{s} - pRevCol{s})) < 1e-12);
  assert(max(abs(tOrig{s} - tRevCol{s})) < 1e-12);
  assert(isequal(mOrig{s}, mRevCol{s}));
end

[~, ~, pOrig2, ~, ~, tOrig2] = std_stat(D, baseArgs{:}, 'paired', {'off' 'on'});
[~, ~, mOrig2] = std_stat(D, baseArgs{:}, 'paired', {'off' 'on'}, 'fieldtripalpha', 0.05);
DrevRow = D;
DrevRow(2, :) = cellfun(@fliplr, DrevRow(2, :), 'UniformOutput', false);
[~, ~, pRevRow, ~, ~, tRevRow] = std_stat(DrevRow, baseArgs{:}, 'paired', {'off' 'on'});
[~, ~, mRevRow] = std_stat(DrevRow, baseArgs{:}, 'paired', {'off' 'on'}, 'fieldtripalpha', 0.05);
for s = 1:2
  assert(max(abs(pOrig2{s} - pRevRow{s})) < 1e-12);
  assert(max(abs(tOrig2{s} - tRevRow{s})) < 1e-12);
  assert(isequal(mOrig2{s}, mRevRow{s}));
end

% 3. Unequal group sizes (8 and 7 subjects) for on/off.
g1c1 = [1 3 2 5 4 6 3 5; 2 1 4 3 5 2 4 3];
g2c1 = [3 5 4 7 6 8 5;   4 3 6 5 7 4 6];
g1c2 = [2 4 3 6 5 7 4 6; 4 2 5 4 6 3 5 4];
g2c2 = [5 6 7 8 7 9 6;   5 5 7 6 8 5 7];
Dunequal = {g1c1 g2c1; g1c2 g2c2};
[~, ~, pUneq, ~, ~, tUneq] = std_stat(Dunequal, baseArgs{:}, 'paired', {'on' 'off'});
m1 = (g1c1 + g1c2) / 2;
m2 = (g2c1 + g2c2) / 2;
if exist('ttest2', 'file')
  [~, pExp, ~, stExp] = ttest2(m1', m2');
  pExp = pExp(:);
  tExp = stExp.tstat(:);
else
  pExp = [0.0298481693170891; 0.009795236742690672];
  tExp = [-2.4385479716263494; -3.023031772868238];
end
assert(max(abs(pUneq{2}(:) - pExp)) < 1e-10);
assert(max(abs(tUneq{2}(:) - tExp)) < 1e-10);

% 4. Missing cell: error in 'main' mode, empty main effect with marginal results in 'marginal' mode.
Dmiss = D;
Dmiss{2, 2} = Dmiss{2, 2}(:, 1:5);
didErr = false;
try
  std_stat(Dmiss, baseArgs{:}, 'paired', {'on' 'off'});
catch err
  didErr = ~isempty(regexpi(err.message, 'marginal'));
end
assert(didErr, 'Expected error on mismatched subject counts in main effect mode');

[pcondM, pgroupM, pinterM, statscondM, statsgroupM, statsinterM] = ...
  std_stat(Dmiss, baseArgs{:}, 'paired', {'on' 'off'}, 'effect', 'marginal');
assert(numel(pcondM) == 2 && ~isempty(pcondM{1}) && ~isempty(pcondM{2}));
assert(numel(pgroupM) == 2 && ~isempty(pgroupM{1}) && ~isempty(pgroupM{2}));
assert(numel(statscondM) == 2 && numel(statsgroupM) == 2);
assert(isempty(pinterM{2}) && isempty(statsinterM{2}));

% 5. Single trials with on/on: concatenates trials as on develop.
[~, ~, pST, ~, ~, tST] = std_stat(D, baseArgs{:}, 'paired', {'on' 'on'}, 'singletrials', 'on');
[Fst1, ~, pst1] = statcondfieldtrip({[D{1,1} D{1,2}]; [D{2,1} D{2,2}]}, ...
  'paired', 'on', 'method', 'analytic', 'mcorrect', 'none', 'alpha', NaN);
[Fst2, ~, pst2] = statcondfieldtrip({[D{1,1} D{2,1}] [D{1,2} D{2,2}]}, ...
  'paired', 'on', 'method', 'analytic', 'mcorrect', 'none', 'alpha', NaN);
assert(max(abs(pST{1}(:) - pst1(:))) < 1e-12 && max(abs(tST{1}(:) - Fst1(:))) < 1e-12);
assert(max(abs(pST{2}(:) - pst2(:))) < 1e-12 && max(abs(tST{2}(:) - Fst2(:))) < 1e-12);

% 6. 3-D data (time x frequency x subject) on a 2x3 design, analytic and montecarlo cluster.
nTime = 4;
nFreq = 5;
nSubj = 6;
D3 = cell(2, 3);
for r = 1:2
  for c = 1:3
    idx = reshape(1:(nTime * nFreq * nSubj), [nTime, nFreq, nSubj]);
    D3{r, c} = sin(idx * (r + 2*c)) + 0.5 * r - 0.25 * c;
  end
end
[~, ~, p3a] = std_stat(D3, baseArgs{:}, 'paired', {'on' 'on'});
assert(isequal(size(p3a{1}), [nTime nFreq]) && isequal(size(p3a{2}), [nTime nFreq]));

[~, ~, p3c] = std_stat(D3, 'mode', 'fieldtrip', 'condstats', 'on', 'groupstats', 'on', ...
  'effect', 'main', 'paired', {'on' 'off'}, 'fieldtripmethod', 'montecarlo', ...
  'fieldtripmcorrect', 'cluster', 'fieldtripnaccu', 40, 'fieldtripalpha', 0.05);
assert(isequal(size(p3c{1}), [nTime nFreq]) && isequal(size(p3c{2}), [nTime nFreq]));

% 7. Direct two-way call to statcondfieldtrip gives a clear error.
didErr2 = false;
try
  statcondfieldtrip(D, 'paired', 'off');
catch err2
  didErr2 = ~isempty(regexpi(err2.message, 'two-way')) && ~isempty(regexpi(err2.message, 'fieldtrip'));
end
assert(didErr2, 'Expected two-way error from statcondfieldtrip');

% 8. std_plotcurve empty interaction panel message in main vs marginal mode.
if ~(exist('OCTAVE_VERSION', 'builtin') && isempty(available_graphics_toolkits()))
  [pcondP, pgroupP, pinterP] = std_stat(D, baseArgs{:}, 'paired', {'on' 'off'});
  std_plotcurve(1:2, D, 'condstats', pcondP, 'groupstats', pgroupP, 'interstats', pinterP, 'effect', 'main');
  txts = findobj(gcf, 'type', 'text');
  foundMain = false;
  for ti = 1:numel(txts)
    s = get(txts(ti), 'String');
    if iscell(s)
      s = strjoin(s, ' ');
    else
      s = [s repmat(' ', size(s, 1), 1)]; %#ok<AGROW>
      s = reshape(s', 1, []);
    end
    s = regexprep(strrep(s, char(10), ' '), '\s+', ' ');
    if ~isempty(strfind(s, 'Interaction not available with FieldTrip statistics')) %#ok<STREMP>
      foundMain = true;
    end
  end
  close(gcf);
  assert(foundMain, 'Expected FieldTrip interaction unavailable text in main effect mode');

  std_plotcurve(1:2, D, 'condstats', pcondP, 'groupstats', pgroupP, 'interstats', pinterP, 'effect', 'marginal');
  txts = findobj(gcf, 'type', 'text');
  foundMarg = false;
  for ti = 1:numel(txts)
    s = get(txts(ti), 'String');
    if iscell(s)
      s = strjoin(s, ' ');
    else
      s = [s repmat(' ', size(s, 1), 1)]; %#ok<AGROW>
      s = reshape(s', 1, []);
    end
    s = regexprep(strrep(s, char(10), ' '), '\s+', ' ');
    if ~isempty(strfind(s, 'Plot main effect to see interaction')) %#ok<STREMP>
      foundMarg = true;
    end
  end
  close(gcf);
  assert(foundMarg, 'Expected Plot main effect text in marginal mode');
end
