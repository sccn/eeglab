if ~exist('sopen', 'file')
  fprintf('Skipping BioSemi new epoch check (BIOSIG is not installed).\n');
  return;
end

function EEG = importnewepochs(file, samples, varargin)
  tmp = [tempname '.bdf'];
  copyfile(file, tmp);
  cleanup = onCleanup(@() delete(tmp));
  fid = fopen(tmp, 'r+');
  closeFile = onCleanup(@() fclose(fid));
  % Set bit 16 in the third Status byte of the selected samples.
  % test.bdf has a 4608 byte header and 17 channels of 256 samples per record.
  for sample = samples
    record = floor((sample-1)/256);
    offset = 4608 + record*13056 + 12288 + mod(sample-1, 256)*3 + 2;
    fseek(fid, offset, 'bof');
    status = fread(fid, 1, 'uint8');
    fseek(fid, offset, 'bof');
    fwrite(fid, bitor(status, 1), 'uint8');
  end
  clear closeFile
  EEG = pop_biosig(tmp, varargin{:});
end

file = fullfile('sample_data', 'test_data', 'test.bdf');
original = pop_biosig(file);
assert(original.nbchan == 16 && original.pnts == 15360);
assert(numel(original.event) == 41);
assert(isequal([original.event.type], [254 repmat(255, 1, 40)]));
assert(isequal([original.event(1:5).latency], [257 415 823 1197 1590]));

% The code falls in the second case and rises again at sample 5466.
% The last case has no sample after the run.
runs = {[5121:5376 10241], 5210:5465, 15306:15360};
boundaries = {[5120.5 10240.5], 5209.5, 15305.5};
for iCase = 1:numel(runs)
  edited = importnewepochs(file, runs{iCase});
  assert(isequaln(edited.data, original.data));
  boundary = strcmp({edited.event.type}, 'boundary');
  assert(isequal([edited.event(boundary).latency], boundaries{iCase}));
  assert(isequaln([edited.event(boundary).duration], NaN(size(boundaries{iCase}))));
  assert(~any(ismember([edited.event.latency], [5377 10242])));
  triggers = edited.event(~boundary);
  assert(isequal([triggers.latency], [original.event.latency]));
  assert(isequal({triggers.type}, [{'254'} repmat({'255'}, 1, 40)]));
  assert(strcmp(triggers([triggers.latency] == 5466).type, '255'));
  assert(isequal([edited.urevent.latency], [edited.event.latency]));
end

% BIOSIG reports a pulse starting inside the run (1590) at its end (1592).
delayed = importnewepochs(file, 1587:1591);
assert(strcmp(delayed.event([delayed.event.latency] == 1592).type, '255'));

% Compare latencies only for a partial import.
partial = importnewepochs(file, runs{1}, 'blockrange', [10 30]);
boundary = strcmp({partial.event.type}, 'boundary');
assert(isequal([partial.event(boundary).latency], 2560.5));
assert(~any([partial.event.latency] == 5377 - 2560));
fprintf('BioSemi new epoch check passed.\n');
