% Smoke and regression checks for mixed (split-plot) STUDY statistics (#1164).
tol = 1e-8;

% A. Eight people: 4 per group, 2 repeated conditions, original and reversed.
Yorig = [1 2; 4 6; 7 8; 10 12; 2 3; 5 6; 8 9; 11 13];
Yrev  = [Yorig(1:4, 1) Yorig(4:-1:1, 2); Yorig(5:8, 1) Yorig(8:-1:5, 2)];

datasetsA = {
  {Yorig(1:4, 1)' Yorig(5:8, 1)'; Yorig(1:4, 2)' Yorig(5:8, 2)'}, ...
  [51.85714286, 0.0938098277, 0.4285714286], ...
  [0.0003629870445, 0.7697383249, 0.5369633244], ...
  [2/256, 54/70, 70/70], ...
  [1, 0, 0];
  {Yrev(1:4, 1)' Yrev(5:8, 1)'; Yrev(1:4, 2)' Yrev(5:8, 2)'}, ...
  [0.2316528398, 21, 0.00191448628], ...
  [0.6473506738, 0.003760308797, 0.966519638], ...
  [166/256, 2/70, 70/70], ...
  [0, 1, 0]
};

for k = 1:size(datasetsA, 1)
  DA      = datasetsA{k, 1};
  refFA   = datasetsA{k, 2};
  refPA   = datasetsA{k, 3};
  refPerm = datasetsA{k, 4};
  refMask = datasetsA{k, 5};

  [Fm, dfm, pm, epsm] = statcondmixed(DA, 'verbose', 'off');
  assert(isequal(dfm, {[1 6], [1 6], [1 6]}));
  assert(abs(epsm - 1) < tol);
  assert(max(abs([Fm{:}] - refFA)) < tol);
  assert(max(abs([pm{:}] - refPA)) < tol);

  [~, ~, pinter, ~, ~, statsinter] = std_stat(DA, 'mode', 'eeglab', ...
    'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', ...
    'method', 'param', 'mcorrect', 'none', 'alpha', NaN);
  assert(max(abs([statsinter{:}] - refFA)) < tol);
  assert(max(abs([pinter{:}] - refPA)) < tol);

  [~, ~, maskA] = std_stat(DA, 'mode', 'eeglab', ...
    'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', ...
    'method', 'param', 'mcorrect', 'none', 'alpha', 0.05);
  assert(isequal([maskA{:}], refMask));

  % Transposed design with pairing {'off', 'on'}: outputs 1 and 2 swap.
  [~, ~, pinterT, ~, ~, statsinterT] = std_stat(DA.', 'mode', 'eeglab', ...
    'paired', {'off', 'on'}, 'condstats', 'on', 'groupstats', 'on', ...
    'method', 'param', 'mcorrect', 'none', 'alpha', NaN);
  assert(max(abs([statsinterT{:}] - refFA([2 1 3]))) < tol);
  assert(max(abs([pinterT{:}] - refPA([2 1 3]))) < tol);

  % A third design variable with a single value adds a flag, not a factor.
  [~, ~, p3var] = std_stat(DA, 'paired', {'on', 'off', 'off'}, 'condstats', 'on', 'groupstats', 'on');
  [~, ~, p3varT] = std_stat(DA.', 'paired', {'off', 'on', 'on'}, 'condstats', 'on', 'groupstats', 'on');
  assert(isequal(p3var, pinter) && isequal(p3varT, pinterT));

  [~, ~, maskAT] = std_stat(DA.', 'mode', 'eeglab', ...
    'paired', {'off', 'on'}, 'condstats', 'on', 'groupstats', 'on', ...
    'method', 'param', 'mcorrect', 'none', 'alpha', 0.05);
  assert(isequal([maskAT{:}], refMask([2 1 3])));

  % Permutation p-values with 5000 random draws must be within 0.03 of exact.
  [~, ~, pPerm] = std_stat(DA, 'mode', 'eeglab', ...
    'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', ...
    'method', 'perm', 'naccu', 5000, 'mcorrect', 'none', 'alpha', NaN);
  assert(max(abs([pPerm{:}] - refPerm)) < 0.03);

  [~, ~, pPermT] = std_stat(DA.', 'mode', 'eeglab', ...
    'paired', {'off', 'on'}, 'condstats', 'on', 'groupstats', 'on', ...
    'method', 'perm', 'naccu', 5000, 'mcorrect', 'none', 'alpha', NaN);
  assert(max(abs([pPermT{:}] - refPerm([2 1 3]))) < 0.03);
end

% B. Three conditions, three groups, unequal sizes n = [12 16 20].
s = (1:48)';
gB = [ones(12, 1); 2 * ones(16, 1); 3 * ones(20, 1)];
YB = [sin(s) sin(2*s + 1) 1.5*sin(3*s + 2)] + repmat(cos(5*s), 1, 3) + ...
  [0*s 0.3*(gB == 2) 0.5*(gB == 3)];
DB = cell(3, 3);
for c = 1:3
  for grp = 1:3
    DB{c, grp} = YB(gB == grp, c)';
  end
end
refFB   = [0.2488080314, 0.4495354868, 1.477694116];
refPB   = [0.7802641848, 0.6407578231, 0.2155736376];
refPGG  = [0.7584588688, 0.6407578231, 0.2204936084];
refEpsB = 0.9056920611;

for rev = 0:1
  if rev
    curDB = DB(:, [3 2 1]);
  else
    curDB = DB;
  end
  [Fb, dfb, pb, epsb] = statcondmixed(curDB, 'verbose', 'off');
  assert(isequal(dfb, {[2 90], [2 45], [4 90]}));
  assert(max(abs([Fb{:}] - refFB)) < tol);
  assert(max(abs([pb{:}] - refPB)) < tol);
  assert(abs(epsb - refEpsB) < tol);

  [FbGG, dfbGG, pbGG, epsbGG] = statcondmixed(curDB, 'sphericity', 'gg', 'verbose', 'off');
  assert(isequal(dfbGG, {[2 90], [2 45], [4 90]}));
  assert(max(abs([FbGG{:}] - refFB)) < tol);
  assert(max(abs([pbGG{:}] - refPGG)) < tol);
  assert(abs(epsbGG - refEpsB) < tol);

  [~, ~, pStdGG, ~, ~, fStdGG] = std_stat(curDB, 'mode', 'eeglab', ...
    'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', ...
    'method', 'param', 'sphericity', 'gg');
  assert(max(abs([fStdGG{:}] - refFB)) < tol);
  assert(max(abs([pStdGG{:}] - refPGG)) < tol);
end

% C. Same formula with equal group sizes n = [16 16 16].
gC = [ones(16, 1); 2 * ones(16, 1); 3 * ones(16, 1)];
YC = [sin(s) sin(2*s + 1) 1.5*sin(3*s + 2)] + repmat(cos(5*s), 1, 3) + ...
  [0*s 0.3*(gC == 2) 0.5*(gC == 3)];
DC = cell(3, 3);
for c = 1:3
  for grp = 1:3
    DC{c, grp} = YC(gC == grp, c)';
  end
end
refFC   = [0.3102369464, 0.2921675588, 1.332628561];
refPC   = [0.7340541894, 0.7480489281, 0.2639688169];
refPCGG = [0.7124839532, 0.7480489281, 0.2668918332];

[~, ~, pC, ~, ~, fC] = std_stat(DC, 'mode', 'eeglab', ...
  'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on');
assert(max(abs([fC{:}] - refFC)) < tol);
assert(max(abs([pC{:}] - refPC)) < tol);

[~, ~, pCGG, ~, ~, fCGG] = std_stat(DC, 'mode', 'eeglab', ...
  'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', 'sphericity', 'gg');
assert(max(abs([fCGG{:}] - refFC)) < tol);
assert(max(abs([pCGG{:}] - refPCGG)) < tol);

% D. Profiles: shuffled IDs, incomplete/ambiguous errors, marginal warning, bootstrap.
DA0 = datasetsA{1, 1};
refFA0 = datasetsA{1, 2};
refPA0 = datasetsA{1, 3};
ids1 = {'S1', 'S2', 'S3', 'S4'};
ids2 = {'S5', 'S6', 'S7', 'S8'};
p1 = [3 1 4 2];
p2 = [4 2 1 3];
Dshuf = {DA0{1, 1}, DA0{1, 2}; DA0{2, 1}(p1), DA0{2, 2}(p2)};
idsShuf = {ids1, ids2; ids1(p1), ids2(p2)};

[~, ~, pShuf, ~, ~, fShuf] = std_stat(Dshuf, 'mode', 'eeglab', ...
  'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', 'subjects', idsShuf);
assert(max(abs([fShuf{:}] - refFA0)) < tol);
assert(max(abs([pShuf{:}] - refPA0)) < tol);

optStruct = pop_statparams([], 'mode', 'eeglab', 'condstats', 'on', 'groupstats', 'on');
optStruct.paired = {'off', 'on'};
optStruct.subjects = idsShuf.';
[~, ~, pShufT, ~, ~, fShufT] = std_stat(Dshuf.', optStruct);
assert(max(abs([fShufT{:}] - refFA0([2 1 3]))) < tol);
assert(max(abs([pShufT{:}] - refPA0([2 1 3]))) < tol);

% Missing person, equal counts with different IDs, ID in two groups, and bootstrap.
Dmiss   = {DA0{1, 1}, DA0{1, 2}; DA0{2, 1}(1:3), DA0{2, 2}};
idsMiss = {ids1, ids2; ids1(1:3), ids2};
idsDiff = {ids1, ids2; {'S1', 'S2', 'S3', 'S9'}, ids2};
idsAmb  = {ids1, {'S4', 'S5', 'S6', 'S7'}; ids1, {'S4', 'S5', 'S6', 'S7'}};

errCases = {
  Dmiss, {'subjects', idsMiss, 'method', 'param'},     'statcondmixed:incomplete';
  DA0,   {'subjects', idsDiff, 'method', 'param'},     'statcondmixed:incomplete';
  DA0,   {'subjects', idsAmb,  'method', 'param'},     'statcondmixed:ambiguous';
  DA0,   {'subjects', {},      'method', 'bootstrap'}, 'statcondmixed:bootstrap'
};

for k = 1:size(errCases, 1)
  curD    = errCases{k, 1};
  curArgs = errCases{k, 2};
  expId   = errCases{k, 3};

  caughtId = '';
  caughtMsg = '';
  try
    std_stat(curD, 'mode', 'eeglab', 'paired', {'on', 'off'}, ...
      'condstats', 'on', 'groupstats', 'on', 'effect', 'main', curArgs{:});
  catch err
    caughtId = err.identifier;
    caughtMsg = err.message;
  end
  assert(strcmp(caughtId, expId), 'Expected %s, got %s', expId, caughtId);
  if strcmp(expId, 'statcondmixed:ambiguous')
    assert(~isempty(strfind(caughtMsg, 'STUDY.design(d).variable(v).pairing'))); %#ok<STREMP>
  end

  ws = warning('off', expId);
  lastwarn('');
  [pcM, pgM, piM, ~, ~, siM] = std_stat(curD, 'mode', 'eeglab', ...
    'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', ...
    'effect', 'marginal', curArgs{:});
  warning(ws);
  assert(numel(pcM) == 2 && numel(pgM) == 2);
  assert(isempty(piM) && isempty(siM));
end

% E. Shapes: 2-D, 3-D and 4-D data carrying A in one feature.
D2 = cell(2, 2);
D3 = cell(2, 2);
D4 = cell(2, 2);
for c = 1:2
  for grp = 1:2
    nSub = numel(DA0{c, grp});
    idxSub = 1:nSub;
    a2 = reshape(sin((1:3)' * idxSub + 3*c + grp), [3, nSub]);
    a2(2, :) = DA0{c, grp};
    D2{c, grp} = a2;

    a3 = reshape(sin((1:6)' * idxSub + 5*c + grp), [2, 3, nSub]);
    a3(2, 3, :) = DA0{c, grp};
    D3{c, grp} = a3;

    a4 = reshape(sin((1:12)' * idxSub + 7*c + grp), [2, 3, 2, nSub]);
    a4(2, 3, 2, :) = DA0{c, grp};
    D4{c, grp} = a4;
  end
end

[~, ~, p2, ~, ~, f2] = std_stat(D2, 'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on');
assert(max(abs([f2{1}(2), f2{2}(2), f2{3}(2)] - refFA0)) < tol);
assert(max(abs([p2{1}(2), p2{2}(2), p2{3}(2)] - refPA0)) < tol);

[~, ~, p3, ~, ~, f3] = std_stat(D3, 'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on');
assert(isequal(size(p3{1}), [2, 3]));
assert(max(abs([f3{1}(2, 3), f3{2}(2, 3), f3{3}(2, 3)] - refFA0)) < tol);
assert(max(abs([p3{1}(2, 3), p3{2}(2, 3), p3{3}(2, 3)] - refPA0)) < tol);

[~, ~, p4, ~, ~, f4] = std_stat(D4, 'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on');
assert(isequal(size(p4{1}), [2, 3, 2]));
assert(max(abs([f4{1}(2, 3, 2), f4{2}(2, 3, 2), f4{3}(2, 3, 2)] - refFA0)) < tol);
assert(max(abs([p4{1}(2, 3, 2), p4{2}(2, 3, 2), p4{3}(2, 3, 2)] - refPA0)) < tol);

% Also check a 3-D group of size 1 where MATLAB drops the trailing singleton dimension.
D3one = {D3{1, 1}, D3{1, 2}(:, :, 1); D3{2, 1}, D3{2, 2}(:, :, 1)};
[F3one, df3one] = statcondmixed(D3one, 'verbose', 'off');
assert(isequal(size(F3one{1}), [2, 3]) && isequal(df3one{2}, [1, 3]));

% F. Permutation and invariance rules: adding person or group constants
% leaves condition and interaction F (and their permutation null) unchanged.
refPermA0 = datasetsA{1, 4};
DsubjShift = {
  DA0{1, 1} + 1e4 * [1 -2 3 -0.5], DA0{1, 2} + 1e4 * [-1.5 0.8 2.2 -1];
  DA0{2, 1} + 1e4 * [1 -2 3 -0.5], DA0{2, 2} + 1e4 * [-1.5 0.8 2.2 -1]
};
[Fsubj, ~, pSubjPerm] = statcondmixed(DsubjShift, 'method', 'perm', 'naccu', 5000, 'verbose', 'off');
assert(abs(Fsubj{1} - refFA0(1)) < tol && abs(Fsubj{3} - refFA0(3)) < tol);
assert(abs(pSubjPerm{1} - refPermA0(1)) < 0.03 && abs(pSubjPerm{3} - refPermA0(3)) < 0.03);

DgrpShift = {DA0{1, 1} + 1e4, DA0{1, 2} - 1e4; DA0{2, 1} + 1e4, DA0{2, 2} - 1e4};
[Fgrp, ~, pGrpPerm] = statcondmixed(DgrpShift, 'method', 'perm', 'naccu', 5000, 'verbose', 'off');
assert(abs(Fgrp{1} - refFA0(1)) < tol && abs(Fgrp{3} - refFA0(3)) < tol);
assert(abs(pGrpPerm{1} - refPermA0(1)) < 0.03 && abs(pGrpPerm{3} - refPermA0(3)) < 0.03);

% An effect without any variance gives NaN, not the ratio of two rounding errors.
v     = sin((1:500)');                    % one value per point
vSubj = sin((1:500)' * (1:48) + 1);       % one value per point and person
vCond = cos((1:500)' * (1:3));            % one value per point and condition
Yzero = zeros(2000, 48, 3);
for c = 1:3
  for sub = 1:48
    Yzero(:, sub, c) = [v; ...                        % the same value everywhere
      vSubj(:, sub); ...                              % no effect of condition
      vSubj(:, sub) + vCond(:, c); ...                % the same effect in everyone
      vCond(:, mod(c + sub, 3) + 1)];                 % the same mean in everyone
  end
end
kinds = kron(eye(4), ones(500, 1)) * [1 1 1; 1 0 1; 0 0 1; 0 1 0]; % effects that must be NaN
ordinary = shiftdim(YB, -1);
Dzero = cell(3, 3);
for c = 1:3
  for grp = 1:3
    Dzero{c, grp} = [Yzero(:, gB == grp, c); ordinary(1, gB == grp, c)];
  end
end
for meth = {'param', 'perm'}
  [~, ~, pNone, ~, ~, fNone] = std_stat(Dzero, 'paired', {'on', 'off'}, ...
    'condstats', 'on', 'groupstats', 'on', 'method', meth{1}, 'naccu', 20);
  assert(isequal(isnan([pNone{:}]), [kinds; 0 0 0] == 1));
  assert(max(abs([fNone{1}(end) fNone{2}(end) fNone{3}(end)] - refFB)) < tol);
end

% G. Controls: fully paired, fully unpaired and simple effects match statcond.
for pairVal = {'on', 'off'}
  [pcG, pgG, piG, scG, sgG, siG] = std_stat(DC, 'mode', 'eeglab', ...
    'paired', {pairVal{1}, pairVal{1}}, 'condstats', 'on', 'groupstats', 'on');
  [~, ~, piG3] = std_stat(DC, 'mode', 'eeglab', ...
    'paired', {pairVal{1}, pairVal{1}, 'off'}, 'condstats', 'on', 'groupstats', 'on');
  assert(isequal(piG3, piG));
  [Fref, ~, pref] = statcond(DC, 'paired', pairVal{1}, 'verbose', 'off');
  for idx = 1:3
    assert(max(abs(siG{idx}(:) - squeeze(Fref{idx}(:)))) < tol);
    assert(max(abs(piG{idx}(:) - squeeze(pref{idx}(:)))) < tol);
  end
  for grp = 1:3
    [Fc1, ~, pc1] = statcond(DC(:, grp), 'paired', pairVal{1}, 'verbose', 'off');
    assert(max(abs(scG{grp}(:) - squeeze(Fc1(:)))) < tol);
    assert(max(abs(pcG{grp}(:) - squeeze(pc1(:)))) < tol);
  end
  for c = 1:3
    [Fg1, ~, pg1] = statcond(DC(c, :), 'paired', pairVal{1}, 'verbose', 'off');
    assert(max(abs(sgG{c}(:) - squeeze(Fg1(:)))) < tol);
    assert(max(abs(pgG{c}(:) - squeeze(pg1(:)))) < tol);
  end
end

[pcMix, pgMix] = std_stat(DB, 'mode', 'eeglab', ...
  'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on');
for grp = 1:3
  [~, ~, pc1] = statcond(DB(:, grp), 'paired', 'on', 'verbose', 'off');
  assert(max(abs(pcMix{grp}(:) - squeeze(pc1(:)))) < tol);
end
for c = 1:3
  [~, ~, pg1] = statcond(DB(c, :), 'paired', 'off', 'verbose', 'off');
  assert(max(abs(pgMix{c}(:) - squeeze(pg1(:)))) < tol);
end

% H. Real STUDY with 3 and 4 subjects and 2 conditions from sample data epochs.
if ~exist('OCTAVE_VERSION', 'builtin')
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));

  condLabels = {'a', 'b'};
  ALLEEG = [];
  commands = {};
  dsIdx = 0;
  for sIdx = 1:7
    subjName = sprintf('S%02d', sIdx);
    if sIdx <= 3
      grpName = 'g1';
    else
      grpName = 'g2';
    end
    subjEEG = EEGep;
    subjEEG.icaweights(1, 1) = subjEEG.icaweights(1, 1) * (1 + 1e-3 * sIdx);
    subjEEG.icawinv = [];
    subjEEG.icaact  = [];
    subjEEG = eeg_checkset(subjEEG);
    for cIdx = 1:2
      dsIdx = dsIdx + 1;
      tr = mod((dsIdx - 1) * 5 + (0:9), EEGep.trials) + 1;
      fname = sprintf('%s_%s.set', subjName, condLabels{cIdx});
      tmpEEG = pop_saveset(pop_select(subjEEG, 'trial', tr), 'filename', fname, 'filepath', folder);
      if isempty(ALLEEG)
        ALLEEG = tmpEEG;
      else
        ALLEEG(dsIdx) = tmpEEG;
      end
      commands{end + 1} = {'index', dsIdx, 'subject', subjName, ...
        'condition', condLabels{cIdx}, 'group', grpName, 'comps', 1:2}; %#ok<AGROW>
    end
  end

  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'mixed_erp', ...
    'updatedat', 'off', 'commands', commands);
  STUDY.filepath = folder;
  STUDY = std_makedesign(STUDY, ALLEEG, 1, 'name', 'CondGroup', ...
    'variable1', 'condition', 'values1', condLabels, ...
    'variable2', 'group', 'values2', {'g1', 'g2'});
  erpimOpts = {'nlines', 5, 'smoothing', 1};
  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {}, 'erp', 'on', ...
    'erpim', 'on', 'erpimparams', erpimOpts, 'recompute', 'on');
  STUDY = pop_statparams(STUDY, 'mode', 'eeglab', 'condstats', 'on', ...
    'groupstats', 'on', 'method', 'param', 'effect', 'main');

  [STUDY, erpdata, ~, pgroupH, pcondH, pinterH] = std_erpplot(STUDY, ALLEEG, ...
    'channels', {'Cz'}, 'noplot', 'on');
  [pcondRef, pgroupRef, pinterRef] = std_stat(erpdata, 'mode', 'eeglab', ...
    'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', 'method', 'param');
  for idx = 1:3
    assert(max(abs(pinterH{idx}(:) - pinterRef{idx}(:))) < tol);
  end
  for idx = 1:2
    assert(max(abs(pcondH{idx}(:) - pcondRef{idx}(:))) < tol);
    assert(max(abs(pgroupH{idx}(:) - pgroupRef{idx}(:))) < tol);
  end

  [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, 'components', 'erp', 'on', ...
    'scalp', 'on', 'erpim', 'on', 'erpimparams', erpimOpts, 'recompute', 'on');
  [~, erpClust, ~, ~, ~, pinterClust] = std_erpplot(STUDY, ALLEEG, 'clusters', 1, 'noplot', 'on');
  [~, ~, pinterClustRef] = std_stat(erpClust, 'mode', 'eeglab', ...
    'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', 'method', 'param');
  for idx = 1:3
    assert(max(abs(pinterClust{idx}(:) - pinterClustRef{idx}(:))) < tol);
  end

  % Channel and cluster ERP images under main and marginal effects.
  for eff = {'main', 'marginal'}
    STUDYIm = pop_statparams(STUDY, 'mode', 'eeglab', 'condstats', 'on', ...
      'groupstats', 'on', 'method', 'param', 'effect', eff{1});
    lastwarn('');

    [~, erpimCh, ~, ~, pgImCh, pcImCh, piImCh] = std_erpimageplot(STUDYIm, ALLEEG, ...
      'channels', {'Cz'}, 'noplot', 'on');
    [pcImChRef, pgImChRef, piImChRef] = std_stat(erpimCh, 'mode', 'eeglab', ...
      'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', 'method', 'param');
    assert(numel(piImCh) == 3 && numel(pcImCh) == 2 && numel(pgImCh) == 2);
    for idx = 1:3
      assert(max(abs(piImCh{idx}(:) - piImChRef{idx}(:))) < tol);
    end
    for idx = 1:2
      assert(max(abs(pcImCh{idx}(:) - pcImChRef{idx}(:))) < tol);
      assert(max(abs(pgImCh{idx}(:) - pgImChRef{idx}(:))) < tol);
    end

    [~, erpimCl, ~, ~, pgImCl, pcImCl, piImCl] = std_erpimageplot(STUDYIm, ALLEEG, ...
      'clusters', 1, 'noplot', 'on');
    [pcImClRef, pgImClRef, piImClRef] = std_stat(erpimCl, 'mode', 'eeglab', ...
      'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on', 'method', 'param');
    assert(numel(piImCl) == 3 && numel(pcImCl) == 2 && numel(pgImCl) == 2);
    for idx = 1:3
      assert(max(abs(piImCl{idx}(:) - piImClRef{idx}(:))) < tol);
    end
    for idx = 1:2
      assert(max(abs(pcImCl{idx}(:) - pcImClRef{idx}(:))) < tol);
      assert(max(abs(pgImCl{idx}(:) - pgImClRef{idx}(:))) < tol);
    end

    [~, warnId] = lastwarn;
    assert(~any(strcmp(warnId, {'statcondmixed:incomplete', 'statcondmixed:ambiguous', 'statcondmixed:bootstrap'})));
  end

  % Reverse design variable order (group first, condition second).
  STUDYrev = std_makedesign(STUDY, ALLEEG, 1, 'name', 'GroupCond', ...
    'variable1', 'group', 'values1', {'g1', 'g2'}, ...
    'variable2', 'condition', 'values2', condLabels);
  [~, erpdataRev, ~, ~, ~, pinterRev] = std_erpplot(STUDYrev, ALLEEG, ...
    'channels', {'Cz'}, 'noplot', 'on');
  assert(isequal(size(erpdataRev), [2, 2]));
  assert(max(abs(pinterRev{1}(:) - pinterRef{2}(:))) < tol);
  assert(max(abs(pinterRev{2}(:) - pinterRef{1}(:))) < tol);
  assert(max(abs(pinterRev{3}(:) - pinterRef{3}(:))) < tol);

  % Both positions as the single value of a third variable: same data, same tests.
  thirdVar = {'variable3', 'position', 'values3', {[1 2]}, 'vartype3', 'categorical'};
  STUDY3 = std_makedesign(STUDY, ALLEEG, 1, 'name', 'ThreeVars', ...
    'variable1', 'condition', 'values1', condLabels, ...
    'variable2', 'group', 'values2', {'g1', 'g2'}, thirdVar{:});
  assert(numel(STUDY3.design(1).variable) == 3);
  [~, erpdata3, ~, ~, ~, pinter3] = std_erpplot(STUDY3, ALLEEG, 'channels', {'Cz'}, 'noplot', 'on');
  assert(isequaln(erpdata3, erpdata) && isequaln(pinter3, pinterH));

  % Measure files before 2024.0 had neither dataset indices nor subject IDs.
  files = dir(fullfile(folder, '*.daterp'));
  assert(numel(files) == 7);
  for k = 1:numel(files)
    filename = fullfile(folder, files(k).name);
    saved = load('-mat', filename, 'trialinfo');
    trialinfo = rmfield(saved.trialinfo, {'index', 'subject'});
    save(filename, 'trialinfo', '-append', '-mat');
  end
  legacy = STUDY;
  legacy.cache = [];
  [legacy, ~, ~, ~, ~, ~, sets, info] = std_readdata(legacy, ALLEEG, 'channels', {'Cz'});
  % No indices, or the right ones when std_readdata takes them from the STUDY.
  assert(isempty(sets) || isequal(sets, {[1 3 5], [7 9 11 13]; [2 4 6], [8 10 12 14]}));
  for c = 1:2
    assert(isequal({info{c,1}.subject}, {'S01', 'S02', 'S03'}));
    assert(isequal({info{c,2}.subject}, {'S04', 'S05', 'S06', 'S07'}));
  end
  for eff = {'main', 'marginal'}
    legacy = pop_statparams(legacy, 'effect', eff{1});
    [~, dataOld, ~, pgOld, pcOld, piOld] = std_erpplot(legacy, ALLEEG, ...
      'channels', {'Cz'}, 'noplot', 'on');
    assert(isequaln(dataOld, erpdata) && isequaln(piOld, pinterH));
    assert(isequaln(pgOld, pgroupH) && isequaln(pcOld, pcondH));
    if exist('ft_freqstatistics', 'file')
      ftStudy = pop_statparams(legacy, 'mode', 'fieldtrip');
      [~, ~, ~, pgFT, pcFT, piFT] = std_erpplot(ftStudy, ALLEEG, 'channels', {'Cz'}, 'noplot', 'on');
      [pcRef, pgRef, piRef] = std_stat(erpdata, 'mode', 'fieldtrip', ...
        'paired', {'on', 'off'}, 'condstats', 'on', 'groupstats', 'on');
      assert(isequaln(pgFT, pgRef) && isequaln(pcFT, pcRef) && isequaln(piFT, piRef));
    end
  end

  % Single subject per group (S01 in g1, S04 in g2): clear stats without error or warning.
  folder1 = fullfile(folder, 'single_per_group');
  mkdir(folder1);
  keepSets = [1 2 7 8];
  ALLEEG1 = ALLEEG(keepSets);
  cmds1 = {};
  for k = 1:numel(keepSets)
    fname1 = sprintf('sub1_%d.set', k);
    ALLEEG1(k) = pop_saveset(ALLEEG1(k), 'filename', fname1, 'filepath', folder1);
    if k <= 2, sName = 'S01'; gName = 'g1'; else sName = 'S04'; gName = 'g2'; end
    cmds1{k} = {'index', k, 'subject', sName, 'condition', condLabels{2 - mod(k, 2)}, ...
      'group', gName, 'comps', 1}; %#ok<AGROW>
  end
  [STUDY1, ALLEEG1] = std_editset([], ALLEEG1, 'name', 'mixed_single', ...
    'updatedat', 'off', 'commands', cmds1);
  STUDY1.filepath = folder1;
  STUDY1 = std_makedesign(STUDY1, ALLEEG1, 1, 'name', 'CondGroup1', ...
    'variable1', 'condition', 'values1', condLabels, ...
    'variable2', 'group', 'values2', {'g1', 'g2'});
  tfOpts = {'cycles', [3 0.5], 'nfreqs', 8, 'ntimesout', 12};
  [STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, {}, 'erp', 'on', ...
    'ersp', 'on', 'itc', 'on', 'erspparams', tfOpts, ...
    'erpim', 'on', 'erpimparams', erpimOpts, 'recompute', 'on');
  [STUDY1, ALLEEG1] = std_precomp(STUDY1, ALLEEG1, 'components', 'erp', 'on', ...
    'scalp', 'on', 'ersp', 'on', 'itc', 'on', 'erspparams', tfOpts, ...
    'erpim', 'on', 'erpimparams', erpimOpts, 'recompute', 'on');
  sixChans = {ALLEEG1(1).chanlocs(1:6).labels};

  for eff = {'main', 'marginal'}
    STUDY1 = pop_statparams(STUDY1, 'mode', 'eeglab', 'condstats', 'on', ...
      'groupstats', 'on', 'method', 'param', 'effect', eff{1});
    STUDY1 = pop_erpparams(STUDY1, 'topotime', []);
    lastwarn('');

    [~, erp6, ~, pg1, pc1, pi1] = std_erpplot(STUDY1, ALLEEG1, 'channels', sixChans, 'noplot', 'on');
    assert(isequal(size(erp6), [2, 2]) && isempty(pg1) && isempty(pc1) && isempty(pi1));

    STUDY1Topo = pop_erpparams(STUDY1, 'topotime', 100);
    [~, erpTopo, ~, pgT, pcT, piT] = std_erpplot(STUDY1Topo, ALLEEG1, 'channels', sixChans, 'noplot', 'on');
    assert(isequal(size(erpTopo), [2, 2]) && isempty(pgT) && isempty(pcT) && isempty(piT));

    [~, ersp1, ~, ~, pgE, pcE, piE] = std_erspplot(STUDY1, ALLEEG1, 'channels', {'Cz'}, 'noplot', 'on');
    assert(isequal(size(ersp1), [2, 2]) && isempty(pgE) && isempty(pcE) && isempty(piE));

    [~, itc1, ~, ~, pgI, pcI, piI] = std_erspplot(STUDY1, ALLEEG1, 'channels', {'Cz'}, 'datatype', 'itc', 'noplot', 'on');
    assert(isequal(size(itc1), [2, 2]) && isempty(pgI) && isempty(pcI) && isempty(piI));

    [~, erpim1, ~, ~, pgIm1, pcIm1, piIm1] = std_erpimageplot(STUDY1, ALLEEG1, 'channels', {'Cz'}, 'noplot', 'on');
    assert(isequal(size(erpim1), [2, 2]) && isempty(pgIm1) && isempty(pcIm1) && isempty(piIm1));

    [~, erpC1, ~, pgCE, pcCE, piCE] = std_erpplot(STUDY1, ALLEEG1, 'clusters', 1, 'noplot', 'on');
    assert(isequal(size(erpC1), [2, 2]) && isempty(pgCE) && isempty(pcCE) && isempty(piCE));

    [~, erspC1, ~, ~, pgCT, pcCT, piCT] = std_erspplot(STUDY1, ALLEEG1, 'clusters', 1, 'noplot', 'on');
    assert(isequal(size(erspC1), [2, 2]) && isempty(pgCT) && isempty(pcCT) && isempty(piCT));

    [~, erpimC1, ~, ~, pgCIm, pcCIm, piCIm] = std_erpimageplot(STUDY1, ALLEEG1, 'clusters', 1, 'noplot', 'on');
    assert(isequal(size(erpimC1), [2, 2]) && isempty(pgCIm) && isempty(pcCIm) && isempty(piCIm));

    [~, warnId] = lastwarn;
    assert(~any(strcmp(warnId, {'statcondmixed:incomplete', 'statcondmixed:ambiguous', 'statcondmixed:bootstrap'})));
  end

  % Equal counts but not the same people (S01 lacks b, S02 lacks a): only the
  % subject IDs show it, with and without a common ERSP baseline.
  keepSets = setdiff(1:numel(ALLEEG), [2 3]);
  cmds2 = commands(keepSets);
  for k = 1:numel(cmds2), cmds2{k}{2} = k; cmds2{k}{end} = 1; end % one component each
  [STUDY2, ALLEEG2] = std_editset([], ALLEEG(keepSets), 'name', 'mixed_incomplete', ...
    'updatedat', 'off', 'commands', cmds2);
  STUDY2.filepath = folder;
  [STUDY2, ALLEEG2] = std_precomp(STUDY2, ALLEEG2, {'Cz'}, 'erp', 'on', ...
    'ersp', 'on', 'erspparams', tfOpts, 'recompute', 'on');
  [STUDY2, ALLEEG2] = std_precomp(STUDY2, ALLEEG2, 'components', ...
    'ersp', 'on', 'erspparams', tfOpts, 'recompute', 'on');
  STUDY2 = pop_statparams(STUDY2, 'mode', 'eeglab', 'condstats', 'on', ...
    'groupstats', 'on', 'method', 'param', 'effect', 'main');
  for extraVar = {{}, thirdVar}
    STUDY2 = std_makedesign(STUDY2, ALLEEG2, 1, 'name', 'CondGroup2', ...
      'variable1', 'condition', 'values1', condLabels, ...
      'variable2', 'group', 'values2', {'g1', 'g2'}, extraVar{1}{:});
    STUDY2.design(1).variable(1).pairing = 'on'; % std_makedesign sets 'off' when someone lacks a condition
    plots = {
      @() std_erpplot(STUDY2, ALLEEG2, 'channels', {'Cz'}, 'noplot', 'on')
      @() std_erspplot(STUDY2, ALLEEG2, 'channels', {'Cz'}, 'subbaseline', 'off', 'noplot', 'on')
      @() std_erspplot(STUDY2, ALLEEG2, 'channels', {'Cz'}, 'subbaseline', 'on', 'noplot', 'on')
      @() std_erspplot(STUDY2, ALLEEG2, 'clusters', 1, 'subbaseline', 'off', 'noplot', 'on')
      @() std_erspplot(STUDY2, ALLEEG2, 'clusters', 1, 'subbaseline', 'on', 'noplot', 'on')
    };
    for k = 1:numel(plots)
      try
        plots{k}();
        error('Expected an incomplete subject error');
      catch err
        assert(strcmp(err.identifier, 'statcondmixed:incomplete'), err.message);
        assert(contains(err.message, 'S01') && contains(err.message, 'S02'));
      end
    end
  end
end
