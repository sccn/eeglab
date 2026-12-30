% Selecting a sub-STUDY by subject, condition or group must match dataset index selection.
if ~exist('OCTAVE_VERSION', 'builtin')
  if ~exist('EEGep', 'var')
    EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
  end
  cmd = cell(1, 3);
  for k = 1:3
    A(k) = EEGep;
    A(k).subject = sprintf('S%02d', k);
    A(k).condition = sprintf('C%d', k);
    A(k).group = sprintf('G%d', k);
    A(k).filename = [A(k).subject '.set'];
    A(k) = eeg_checkset(A(k));
    cmd{k} = {'index', k, 'subject', A(k).subject, 'condition', A(k).condition, 'group', A(k).group};
  end
  [S, A] = std_editset([], A, 'updatedat', 'off', 'commands', cmd);

  [Tsubj, Bsubj] = std_substudy(S, A, 'subject', {'S02', 'S03'});
  [Tcond, Bcond] = std_substudy(S, A, 'condition', {'C2', 'C3'});
  [Tgrp,  Bgrp]  = std_substudy(S, A, 'group', {'G2', 'G3'});
  [Tdat,  Bdat]  = std_substudy(S, A, 'dataset', [2 3]);

  pairs = {{Tsubj, Bsubj}, {Tcond, Bcond}, {Tgrp, Bgrp}, {Tdat, Bdat}};
  for k = 1:numel(pairs)
    Tk = pairs{k}{1};
    Bk = pairs{k}{2};
    assert(numel(Bk) == 2);
    assert(isequal({Bk.subject}, {'S02', 'S03'}));
    assert(isequal({Tk.datasetinfo.subject}, {'S02', 'S03'}));
    assert(isequal([Tk.datasetinfo.index], [1 2]));
    assert(isequaln(Tk, Tdat));
    assert(isequaln(Bk, Bdat));
  end

  % Multiple label filters intersect.
  [Tint, Bint] = std_substudy(S, A, 'subject', {'S02', 'S03'}, 'condition', {'C1', 'C2'});
  assert(numel(Bint) == 1);
  assert(isequal({Bint.subject}, {'S02'}));
  assert(isequal({Tint.datasetinfo.subject}, {'S02'}));
  assert(isequal([Tint.datasetinfo.index], 1));

  % With rmdat off, all datasets remain in ALLEEG and STUDY.datasetinfo.
  [Tkeep, Bkeep] = std_substudy(S, A, 'subject', {'S02', 'S03'}, 'rmdat', 'off');
  [TkeepRef, BkeepRef] = std_substudy(S, A, 'dataset', [2 3], 'rmdat', 'off');
  assert(numel(Bkeep) == 3);
  assert(isequal({Bkeep.subject}, {'S01', 'S02', 'S03'}));
  assert(isequal([Tkeep.datasetinfo.index], [1 2 3]));
  assert(isequaln(Tkeep, TkeepRef));
  assert(isequaln(Bkeep, BkeepRef));

  % A selection that keeps no dataset raises a clear error.
  emptySel = {{'subject', {'S01'}, 'condition', {'C2'}}, {'subject', {'missing'}}, ...
              {'condition', {'missing'}}, {'group', {'missing'}}, {'dataset', 99}};
  rmdat = {'on', 'off'};
  for k = 1:numel(emptySel)
    for r = 1:2
      msg = '';
      try
        std_substudy(S, A, emptySel{k}{:}, 'rmdat', rmdat{r});
      catch err
        msg = err.message;
      end
      assert(~isempty(strfind(msg, 'std_substudy selection removed every dataset')));
    end
  end

  % An unmatched label next to a matching one is still accepted.
  [~, Bmix] = std_substudy(S, A, 'subject', {'S02', 'missing'});
  assert(isequal({Bmix.subject}, {'S02'}));
end
