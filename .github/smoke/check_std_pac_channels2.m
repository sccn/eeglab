% A phase channel alone selects all amplitude channels, even with ICA.
% std_savedat needs datetime, which Octave lacks (#1340).
if exist('OCTAVE_VERSION', 'builtin')
  return
end

folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
EEG = pop_select(EEGep, 'trial', 1:5);
EEG = pop_subcomp(EEG, 4:size(EEG.icaweights, 1), 0);
EEG.filepath = folder;
EEG.filename = 'S1.set';
EEG = eeg_checkset(EEG);
L = {EEG.chanlocs.labels};
opt = {'freqs', [20 40], 'freqphase', 10, 'nfreqs', 4, 'timesout', -200:50:1000};
phase = {'channels2', {'F3'}, opt{:}};
file = fullfile(folder, 'S1.datpac');
ica = fullfile(folder, 'S1.icapac');

x = std_pac(EEG, phase{:}, 'recompute', 'on');
assert(isequal(size(x), [32 1 4 25]));
assert(isfile(file) && ~isfile(ica));
base = fullfile(folder, 'explicit');
ref = std_pac(EEG, 'channels1', L, phase{:}, 'outputfile', base);
assert(isequaln(x, ref));
saved = load('-mat', file);
expected = load('-mat', [base '.datpac']);
skip = {'date', 'datafile'};
assert(isequaln(rmfield(saved, skip), rmfield(expected, skip)));
assert(isequal(saved.chanlabels1, L) && isequal(saved.chanlabels2, {'F3'}));

% A marked value distinguishes reuse from recomputation.
saved.chan1_3_pac(1) = 12345;
std_savedat(file, saved);
hit = std_pac(EEG, phase{:});
assert(hit(1) == 12345);
hit = std_pac(EEG, phase{:}, 'getparams', 'on');
assert(hit(1) == 12345);

plain = EEG;
[plain.icaweights, plain.icasphere, plain.icawinv, plain.icaact, plain.icachansind] = deal([]);
plain = eeg_checkset(plain);
assert(isequaln(x, std_pac(plain, phase{:}, 'recompute', 'on')));
assert(isequaln(x, std_pac(EEG, 'channels1', [], phase{:}, 'recompute', 'on')));
try
  std_pac(EEG, 'components2', 2, phase{:});
  error('Expected mixed phase selectors to fail');
catch err
  assert(strcmp(err.message, 'Cannot compute PAC for components and channels at the same time'));
end

components = std_pac(EEG, opt{:});
assert(isequal(size(components), [3 3 4 25]) && isfile(ica));
amplitude = std_pac(EEG, 'channels1', {'F3'}, opt{:});
assert(isequal(size(amplitude), [1 32 4 25]) && isfile(file));
