% Use five channels from two blocks of ten recorded epochs.
if ~exist('EEGep', 'var')
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
end
a = squeeze(EEGep.data(1:5, 1, 1:10));
b = squeeze(EEGep.data(1:5, 1, 11:20));

% Read the actual permutation count reported by statcond.
cases = {
  {'alpha', NaN}                                    2000
  {'alpha', 0.05}                                   2000
  {'alpha', 0.05, 'mcorrect', 'bonferoni'}          2000
  {'alpha', 0.05, 'mcorrect', 'holms'}              2000
  {'alpha', 0.05, 'mcorrect', 'fdr'}                2000
  {'alpha', 0.01}                                   4000
  {'alpha', [0.05 0.01]}                            4000
  {'alpha', [0.01 0.05]}                            4000
  {'alpha', 0.05, 'mcorrect', 'fdr', 'naccu', 200}   200
};
for k = 1:size(cases, 1)
  out = evalc('std_stat({a; b}, ''condstats'', ''on'', ''method'', ''perm'', cases{k, 1}{:});');
  tok = regexp(out, 'Permutations \(of (\d+)\)', 'tokens');
  assert(~isempty(tok), 'No permutation count in case %d', k);
  actual = str2double(tok{1}{1});
  assert(actual == cases{k, 2}, 'Case %d expected %d permutations, got %d', k, cases{k, 2}, actual);
end

% For five tests at alpha 0.05 the first count with 2*N/(n+1) < alpha is 200.
% Method, correction, naccu, alpha, expect warning
cases = {
  'perm'         'bonferoni'  100  0.05  true
  'perm'         'holms'      100  0.05  true
  'permutation'  'bonferoni'  100  0.05  true
  'bootstrap'    'holms'      100  0.05  true
  'perm'         'bonferoni'  199  0.05  true
  'perm'         'bonferoni'  200  0.05  false
  'perm'         'holms'      199  0.05  true
  'perm'         'holms'      200  0.05  false
  'perm'         'bonferoni'  400  0.05  false
  'perm'         'bonferoni'   []  0.05  false
  'perm'         'fdr'        100  0.05  false
  'param'        'bonferoni'  100  0.05  false
  'parametric'   'bonferoni'  100  0.05  false
  'perm'         'bonferoni'  100   NaN  false
};
for k = 1:size(cases, 1)
  opts = {'method', cases{k, 1}, 'mcorrect', cases{k, 2}, 'naccu', cases{k, 3}, 'alpha', cases{k, 4}};
  lastwarn('');
  evalc('std_stat({a; b}, ''condstats'', ''on'', opts{:});');
  msg = lastwarn;
  warned = ~isempty(strfind(msg, 'too few permutations'));
  assert(warned == cases{k, 5}, 'Unexpected warning status in case %d', k);
  if warned
    assert(~isempty(strfind(msg, 'at least 200 permutations')), 'Wrong minimum in case %d', k);
  end
end

% With a very large effect no test passes at 199 and all pass at 200.
a = squeeze(EEGep.data(1:5, 1, 1:20));
b = squeeze(EEGep.data(1:5, 1, 21:40)) + 1000;
for method = {'bonferoni', 'holms'}
  for n = [199 200]
    mask = std_stat({a; b}, 'condstats', 'on', 'method', 'perm', 'mcorrect', method{1}, 'naccu', n, 'alpha', 0.05);
    assert(all((mask{1}(:) > 0) == (n == 200)), 'Wrong %s mask at %d permutations', method{1}, n);
  end
end
