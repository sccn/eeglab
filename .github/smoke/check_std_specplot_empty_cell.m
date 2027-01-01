% std_specplot subtracts the subject mean when a design cell is empty (issue 1499).
if ~exist('OCTAVE_VERSION', 'builtin')
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  E = pop_select(EEGep, 'trial', 1:6, 'channel', {'Pz' 'Cz'});
  E.icaact = []; E.icaweights = []; E.icasphere = []; E.icawinv = []; E.icachansind = [];
  T = {'S01' 'a' 'g1'; 'S02' 'b' 'g1'; 'S03' 'b' 'g2'; 'S04' 'a' 'g2'};
  for n = [3 4] % 3 subjects: nobody in condition a of group g2. 4: every cell filled
    clear A cmd
    for k = 1:n
      F = E;
      F.data = F.data * (1 + k/10);
      A(k) = pop_saveset(F, 'filename', sprintf('n%d_%s.set', n, T{k,1}), 'filepath', folder);
      cmd{k} = {'index' k 'subject' T{k,1} 'condition' T{k,2} 'group' T{k,3}};
    end
    [S, A] = std_editset([], A, 'name', 'emptycell', 'updatedat', 'off', 'commands', cmd);
    S.filepath = folder;
    S = std_makedesign(S, A, 1, 'variable1', 'condition', 'values1', {'a' 'b'}, ...
      'variable2', 'group', 'values2', {'g1' 'g2'});
    [S, A] = std_precomp(S, A, {}, 'spec', 'on', 'interp', 'off', 'recompute', 'on', ...
      'specparams', {'specmode', 'psd'});
    S = pop_statparams(S, 'condstats', 'on', 'mode', 'eeglab', 'method', 'param');
    for channels = {{'Pz'}, {'Pz' 'Cz'}}
      opts = {'channels', channels{1}, 'noplot', 'on'};
      % The two channel control fails in statcond even with subtraction off.
      if numel(channels{1}) > 1
        opts = [opts {'condstats', 'off'}];
      end
      [~, off] = std_specplot(S, A, opts{:});
      [~, on]  = std_specplot(S, A, opts{:}, 'subtractsubjectmean', 'on');
      filled = ~cellfun(@isempty, off);
      assert(isequal(size(on), [2 2]) && nnz(filled) == n);
      assert(isequal(~cellfun(@isempty, on), filled));
      vals = off(filled);
      m = 0;
      for k = 1:n, m = m + vals{k}; end
      m = m / n;
      got = on(filled);
      for k = 1:n, assert(max(abs(got{k}(:) - (vals{k}(:) - m(:)))) < 1e-4); end
    end
  end
end
