if ~exist('sopen', 'file')
  fprintf('Skipping channel selection check (BIOSIG is not installed).\n');
  return;
end

function checkinvalid(file, channel)
  try
    pop_biosig(file, 'channels', channel);
  catch err
    assert(strcmp(err.message, 'channels must be 1-based indices into the recording') || ...
      strcmp(err.message, 'No signal channels remain after removing the event channel'));
    return;
  end
  error('Expected channel %d to be rejected', channel);
end

function checkstatus(file, original)
  fid = fopen(file, 'r');
  bytes = fread(fid, Inf, '*uint8');
  fclose(fid);
  tmp = [tempname '.bdf'];
  cleanup = onCleanup(@() delete(tmp));

  % Move Status to position 5 in each header field and each data record.
  order = 1:17;
  order([5 17]) = [17 5];
  moved = bytes;
  offset = 256;
  for width = [16 80 8 8 8 8 8 80 8 32]
    indices = offset + (1:width*17);
    field = reshape(bytes(indices), width, 17);
    moved(indices) = field(:,order);
    offset = offset + width*17;
  end
  records = reshape(bytes(offset+1:end), 3*256, 17, []);
  moved(offset+1:end) = records(:,order,:);
  fid = fopen(tmp, 'w');
  fwrite(fid, moved, 'uint8');
  fclose(fid);
  selected = pop_biosig(tmp, 'channels', 5:7);
  assert(isequal({selected.chanlocs.labels}, {'A6', 'A7'}));
  assert(isequaln(selected.data, original.data(6:7,:)));
  assert(isequaln(selected.event, original.event));

  % An uppercase label exercises extraction from the last data channel.
  bytes(256 + 16*16 + (1:6)) = 'STATUS';
  fid = fopen(tmp, 'w');
  fwrite(fid, bytes, 'uint8');
  fclose(fid);
  fullImport = pop_biosig(tmp);
  selected = pop_biosig(tmp, 'channels', 1:3);
  assert(isequaln(selected.data, fullImport.data(1:3,:)));
  assert(~isempty(fullImport.event) && isequaln(selected.event, fullImport.event));
end

for ext = {'edf', 'bdf'}
  file = fullfile('sample_data', 'test_data', ['test.' ext{1}]);
  isBdf = strcmp(ext{1}, 'bdf');
  original = pop_biosig(file);
  assert(numel(original.event) == 41*isBdf);
  for selection = {1:3, [3 1], 1:(16+isBdf)}
    channels = selection{1};
    rows = channels(channels <= 16);
    selected = pop_biosig(file, 'channels', channels);
    assert(selected.nbchan == numel(rows));
    assert(isequaln(selected.data, original.data(rows,:)));
    assert(isequal({selected.chanlocs.labels}, {original.chanlocs(rows).labels}));
    assert(isequaln(selected.event, original.event));
    assert(isequaln(selected.urevent, original.urevent));
  end
  checkinvalid(file, 0);
  checkinvalid(file, 99);
  selected = pop_biosig(file, 'channels', 2:4);
  expected = pop_reref(selected, 1, 'keepref', 'on');
  referenced = pop_biosig(file, 'channels', 2:4, 'ref', 1);
  assert(isequaln(referenced.data, expected.data));
  blocks = pop_biosig(file, 'channels', 1:3, 'blockepoch', 'on');
  assert(isequaln(blocks.data, reshape(original.data(1:3,:), 3, 256, 60)));
  if isBdf
    checkinvalid(file, 17);
    selected = pop_biosig(file, 'channels', [1 2 17], 'importevent', 'off');
    assert(isempty(selected.event) && isequaln(selected.data, original.data(1:2,:)));
    assert(isequal({selected.chanlocs.labels}, {'A1', 'A2'}));
    checkstatus(file, original);
  end
end
fprintf('BIOSIG channel selection check passed.\n');
