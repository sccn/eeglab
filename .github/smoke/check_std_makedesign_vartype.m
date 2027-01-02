% Check default types, history and trial selection for variables 3 and 4.
if ~exist('EEGep', 'var')
  EEGep = pop_loadset('eeglab_data_epochs_ica.set', 'sample_data/');
end
specs = {'S1', 'a', 'g1'; 'S1', 'b', 'g1'; 'S2', 'a', 'g2'; 'S2', 'b', 'g2'};
A = [];
for k = 1:4
  sub = pop_select(EEGep, 'trial', (k - 1) * 20 + (1:20));
  sub.subject = specs{k, 1};
  sub.condition = specs{k, 2};
  sub.group = specs{k, 3};
  for j = 1:length(sub.event)
    if isequal(sub.event(j).position, 1) || sub.event(j).epoch <= 10
      sub.event(j).block = 'keep';
    else
      sub.event(j).block = 'drop';
    end
  end
  A = [A eeg_checkset(sub, 'eventconsistency')];
end
[S0, A0] = std_editset([], A, 'name', 'v', 'updatedat', 'off');
[S0, ~] = std_maketrialinfo(S0, A0);
base = {'variable1', 'condition', 'values1', {'a', 'b'}, ...
  'variable2', 'group', 'values2', {'g1', 'g2'}};
pos = {'variable3', 'position', 'values3', {1}};
block = {'variable3', 'block', 'values3', {'keep'}};
fourth = {'variable4', 'position', 'values4', {1}};
ALLEEG = A0;
[D, com] = std_makedesign(S0, A0, 1, base{:}, pos{:});
assert(strcmp(D.design(1).variable(3).vartype, 'categorical'));
assert(~isempty(regexp(com, '''vartype3'',\s*''categorical''', 'once')));
STUDY = S0;
eval(com);
assert(isequal(STUDY.design(1), D.design(1)));
R = std_makedesign(S0, A0, 1, D.design(1));
assert(isequal(R.design(1), D.design(1)));

[D, com] = std_makedesign(S0, A0, 1, base{:}, block{:}, fourth{:});
assert(isequal({D.design(1).variable(3:4).vartype}, {'categorical', 'categorical'}));
STUDY = S0;
eval(com);
assert(isequal(STUDY.design(1), D.design(1)));
legacy = D.design(1);
legacy.variable = rmfield(legacy.variable, 'vartype');
R = std_makedesign(S0, A0, 1, legacy);
assert(isequal(R.design(1), D.design(1)));

% Only purely categorical designs move single values to the end.
one = base;
one{4} = {'a'};
for n = 3:4
  args = pos;
  if n == 4, args = [block fourth]; end
  [D, com] = std_makedesign(S0, A0, 1, one{:}, args{:}, sprintf('vartype%d', n), 'continuous');
  assert(strcmp(D.design(1).variable(n).vartype, 'continuous'));
  assert(strcmp(D.design(1).variable(1).label, 'condition'));
  STUDY = S0;
  eval(com);
  assert(isequal(STUDY.design(1), D.design(1)));
  R = std_makedesign(S0, A0, 1, D.design(1));
  assert(isequal(R.design(1), D.design(1)));
end
D = std_makedesign(S0, A0, 1, one{:}, 'variable3', 'position', 'values3', {1, 2});
assert(isequal({D.design(1).variable.label}, {'group', 'position', 'condition'}));

% std_savedat requires datetime.
if exist('OCTAVE_VERSION', 'builtin'), return; end
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
for k = 1:4
  A(k) = pop_saveset(A(k), 'filename', sprintf('data%d.set', k), 'filepath', folder);
end
[S, A] = std_editset([], A, 'name', 'v', 'filepath', folder, 'updatedat', 'off');
[S, ~] = std_maketrialinfo(S, A);
[S, A] = std_precomp(S, A, {}, 'savetrials', 'on', 'recompute', 'on', 'erp', 'on');
readArgs = {'channels', {'Cz'}, 'datatype', 'erp', 'singletrials', 'on'};
counts = @(cells) cellfun(@(x) size(x, 2), cells);
D = std_makedesign(S, A, 1, base{:}, pos{:});
[~, d] = std_readdata(D, A, readArgs{:});
assert(strcmp(D.design(1).variable(3).vartype, 'categorical'));
assert(isequal(counts(d), [10 10; 10 10]));
D = std_makedesign(S, A, 1, base{:}, pos{:}, 'vartype3', 'categorical');
[~, dc] = std_readdata(D, A, readArgs{:});
assert(isequal(d, dc));
cz = strcmpi({A(1).chanlocs.labels}, 'Cz');
for k = 1:4
  keep = [S.datasetinfo(k).trialinfo.position] == 1;
  assert(isequal(d{k}, squeeze(A(k).data(cz, :, keep))));
end
D = std_makedesign(S, A, 1, base{:}, block{:});
[~, db] = std_readdata(D, A, readArgs{:});
assert(isequal(counts(db), [15 15; 15 15]));
D = std_makedesign(S, A, 1, base{:}, block{:}, fourth{:});
[~, df] = std_readdata(D, A, readArgs{:});
assert(isequal(df, d));
D = std_makedesign(S, A, 1, base{:}, pos{:}, 'vartype3', 'continuous');
[~, d3] = std_readdata(D, A, readArgs{:});
assert(isequal(counts(d3), [20 20; 20 20]));
D = std_makedesign(S, A, 1, base{:}, block{:}, fourth{:}, 'vartype4', 'continuous');
[~, d4] = std_readdata(D, A, readArgs{:});
assert(isequal(counts(d4), [15 15; 15 15]));
clear cleanup
