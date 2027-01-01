% A latphase grid has no time or frequency axis, even when both fit inside it.
% std_savedat needs datetime, which Octave lacks (#1340).
if exist('OCTAVE_VERSION', 'builtin')
  return
end

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
E = pop_select(EEGep, 'trial', 1:6);
E.filepath = folder;
E.filename = 'S1.set';
E.subject = 'S1';
E = eeg_checkset(E);
L = {E.chanlocs.labels};
comp = {'components1', 1, 'components2', 2};
chan = {'channels1', L(1), 'channels2', L(2)};
opts = {'freqs', [20 40], 'nfreqs', 4, 'freqphase', 10, 'timesout', -200:50:1000};
lat = [opts {'method', 'latphase'}];
file = fullfile(folder, 'S1.icapac');

for pass = 1:2
  [X, t, f, p] = std_pac(E, comp{:}, lat{:});
  F = load('-mat', file);
  assert(isequal(size(X), [32 32]), 'Returned %s, saved %s', mat2str(size(X)), mat2str(size(F.comp1_2_pac)));
  assert(isequaln(X, double(F.comp1_2_pac)) && isempty(t) && isempty(f));
  assert(isequal(p.times, F.times) && isequal(p.freqs, F.freqs));

  [X, t, f] = std_pac(E, chan{:}, lat{:});
  C = load('-mat', fullfile(folder, 'S1.datpac'));
  assert(isequal(size(X), [32 32]) && isequaln(X, double(C.chan1_2_pac)));
  assert(isempty(t) && isempty(f));
end

for range = {{'timerange', [0 200]}, {'freqrange', [24 33]}}
  try
    std_pac(E, comp{:}, lat{:}, range{1}{:});
    error('Expected a latphase range error');
  catch err
    assert(strcmp(err.message, 'std_pac: ''timerange'' and ''freqrange'' cannot be used with the ''latphase'' method'));
  end
end

STUDY.filename = 'S1.study';
STUDY.subject = {E.subject};
STUDY.datasetinfo.subject = E.subject;
STUDY.condition = {};
STUDY.group = {};
for k = 1:2
  STUDY.cluster(k).setinds = {1};
  STUDY.cluster(k).allinds = {k};
end
try
  STUDY = std_readpac(STUDY, E, 'clusters1', 1, 'clusters2', 2, 'forceread', 'on', lat{:});
  assert(isequaln(STUDY.cluster(1).pacdata{2}{1,1}, double(F.comp1_2_pac)));
catch err
  % Until #1335, std_readpac calls a missing helper before reading any data.
  if ~strcmp(err.identifier, 'MATLAB:UndefinedFunction') || ~contains(err.message, 'std_convertoldsetformat')
    rethrow(err);
  end
  warning('Skipping the STUDY read because std_convertoldsetformat is missing');
end

X = std_pac(E, 'components1', [1 2], 'components2', 3, lat{:});
F = load('-mat', file);
assert(isequal(size(X), [2 1 32 32]));
assert(isequaln(squeeze(X(1,1,:,:)), double(F.comp1_3_pac)));
assert(isequaln(squeeze(X(2,1,:,:)), double(F.comp2_3_pac)));

X = std_pac(E, comp{:}, opts{:}, 'method', 'corrsin');
F = load('-mat', file);
assert(isequal(size(X), [4 25]) && isequaln(X, double(F.comp1_2_pac)));
