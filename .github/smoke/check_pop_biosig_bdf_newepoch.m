if ~exist('sopen', 'file')
  fprintf('Skipping BioSemi new epoch check (BIOSIG is not installed).\n');
  return;
end

file = fullfile('sample_data', 'test_data', 'test.bdf');
original = pop_biosig(file);
assert(original.nbchan == 16 && original.pnts == 15360);
assert(numel(original.event) == 41);
assert(isequal([original.event.type], [254 repmat(255, 1, 40)]));
assert(isequal([original.event(1:5).latency], [257 415 823 1197 1590]));

edited = importnewepochs(file);
assert(isequaln(edited.data, original.data));
assert(numel(edited.event) == 43);
boundary = strcmp({edited.event.type}, 'boundary');
assert(isequal([edited.event(boundary).latency], [5120.5 10240.5]));
assert(isequaln([edited.event(boundary).duration], [NaN NaN]));
assert(~any(ismember([edited.event.latency], [5377 10242])));
assert(isequal([edited.event(~boundary).latency], [original.event.latency]));
assert(isequal({edited.event(~boundary).type}, [{'254'} repmat({'255'}, 1, 40)]));
fprintf('BioSemi new epoch check passed.\n');

function EEG = importnewepochs(file)
  tmp = [tempname '.bdf'];
  copyfile(file, tmp);
  cleanup = onCleanup(@() delete(tmp));
  fid = fopen(tmp, 'r+');
  closeFile = onCleanup(@() fclose(fid));
  % Set bit 16 in the third Status byte for one record and one single sample.
  % test.bdf has a 4608 byte header and 17 channels of 256 samples per record.
  for sample = [5121:5376 10241]
    record = floor((sample-1)/256);
    offset = 4608 + record*13056 + 12288 + mod(sample-1, 256)*3 + 2;
    fseek(fid, offset, 'bof');
    status = fread(fid, 1, 'uint8');
    fseek(fid, offset, 'bof');
    fwrite(fid, bitor(status, 1), 'uint8');
  end
  clear closeFile
  EEG = pop_biosig(tmp);
end
