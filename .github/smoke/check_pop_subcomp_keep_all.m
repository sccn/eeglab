% Retaining every component leaves the entire dataset unchanged (issue 1306).
n = size(EEGep.icaweights, 1);
output = evalc('[OUT, com] = pop_subcomp(EEGep, 1:n, 0, 1);');
assert(~isempty(strfind(output, 'no rejection performed')));
assert(isempty(com));
assert(isequaln(OUT, EEGep));

% Retaining all but the first component still removes it.
[KEEP, comKeep] = pop_subcomp(EEGep, 2:n, 0, 1);
REM = pop_subcomp(EEGep, 1, 0, 0);
assert(size(KEEP.icaweights, 1) == n-1);
assert(isequal(KEEP.data, REM.data));
assert(~isempty(strfind(comKeep, ', 0, 1);')));

% Invalid removal indices still raise the range error.
for index = [0 n+1]
  didErr = false;
  try
    pop_subcomp(EEGep, index, 0, 0);
  catch err
    didErr = strcmp(err.message, 'Component index out of range');
  end
  assert(didErr);
end

% A retain list cannot be applied without an ICA decomposition.
noICA = EEGep;
noICA.icaweights = [];
noICA.icasphere = [];
noICA.icawinv = [];
noICA.icaact = [];
noICA.icachansind = [];
didErr = false;
try
  pop_subcomp(noICA, 1:5, 0, 1);
catch err
  didErr = strcmp(err.message, 'No ICA decomposition found. Run pop_runica first.');
end
assert(didErr);
