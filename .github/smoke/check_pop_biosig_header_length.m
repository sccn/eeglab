if ~exist('sopen', 'file')
  fprintf('Skipping header length check (BIOSIG is not installed).\n');
  return;
end

function checkheaderlength()
  file = fullfile('sample_data', 'test_data', 'test.bdf');
  out = evalc('original = pop_biosig(file);');
  assert(~contains(out, 'may be corrupted'));
  out = evalc('pop_biosig(fullfile(''sample_data'', ''test_data'', ''test.edf''));');
  assert(~contains(out, 'may be corrupted'));

  % Pad the header by 256 bytes and keep the original signal records intact.
  fid = fopen(file, 'r');
  bytes = fread(fid, Inf, '*uint8');
  fclose(fid);
  bytes(185:192) = '4864    ';
  tmp = [tempname '.bdf'];
  cleanup = onCleanup(@() delete(tmp));
  fid = fopen(tmp, 'w');
  fwrite(fid, [bytes(1:4608); repmat(uint8(' '), 256, 1); bytes(4609:end)], 'uint8');
  fclose(fid);

  full = evalc('edited = pop_biosig(tmp);');
  subset = evalc('selected = pop_biosig(tmp, ''channels'', 1:3);');
  for out = {full, subset}
    assert(count(out{1}, 'may be corrupted') == 1);
    assert(contains(out{1}, 'may be corrupted. Its header gives a length of 4864 bytes, but its 17 channels need 4608 bytes.'));
  end
  reference = pop_biosig(file, 'channels', 1:3);
  assert(isequaln(selected.data, reference.data));
  assert(isequaln(selected.event, reference.event));
  assert(isequaln(edited.data, original.data));
  assert(isequaln(edited.event, original.event));
end

checkheaderlength();
fprintf('Header length check passed.\n');
