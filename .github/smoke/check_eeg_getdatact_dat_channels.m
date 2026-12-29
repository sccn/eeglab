% Compare selective legacy .dat reads with the same epochs in memory.
if exist('openedFiles', 'builtin') || exist('openedFiles', 'file')
  open_files = @openedFiles;
else
  open_files = @() fopen('all');
end

function write_dat(file, data)
  fid = fopen(file, 'w', 'ieee-le');
  cleanup = onCleanup(@() fclose(fid));
  assert(fwrite(fid, data(:, :)', 'float32') == numel(data));
end

function check_loadmode(source, reference)
  for request = {[5 2], [5 2 5]}
    q = request{1};
    subset = pop_loadset('filename', source.filename, 'filepath', source.filepath, 'loadmode', q);
    assert(subset.nbchan == numel(q) && isequal(subset.datachannel, q));
    assert(isequal({subset.chanlocs.labels}, {reference.chanlocs(q).labels}));
    assert(isequal(subset.data, reference.data(q, :, :)), ...
      'Wrong samples for %s with loadmode %s', source.filename, mat2str(q));
  end
end

function check_dat_channels(EEGep, open_files)
  D = pop_select(EEGep, 'channel', {'Fz' 'Cz' 'Pz' 'Oz' 'C3'});
  [folder, name] = fileparts(tempname);
  T = D;
  T.filepath = folder;
  T.data = [name '.dat'];
  T.filename = [name '.set'];
  file = fullfile(folder, T.data);
  write_dat(file, D.data);
  cleanup = onCleanup(@() delete(file));

  requests = {[5 2], [7 5 2 5], [2 7], 6, 7, []};
  rows = {[2 5], [2 5], 2, [], [], 1:5};
  for k = 1:numel(requests)
    for shape = {'3d', '2d'}
      args = {'channel', requests{k}, 'reshape', shape{1}};
      expected = D.data(rows{k}, :, :);
      if strcmp(shape{1}, '2d'), expected = expected(:, :); end
      for source = {D, T}
        actual = eeg_getdatact(source{1}, args{:});
        assert(isa(actual, class(expected)) && isequal(actual, expected), ...
          'Unexpected %s data for channels %s', shape{1}, mat2str(requests{k}));
      end
    end
  end

  % pop_loadset must put the selected rows back in label order, including repeats.
  T.datfile = T.data;
  setfile = fullfile(folder, T.filename);
  save(setfile, '-struct', 'T', '-mat');
  cleanup_set = onCleanup(@() delete(setfile));
  check_loadmode(T, D);
  check_loadmode(EEGep, EEGep);

  % A seek beyond EOF and a read at EOF must both close the file.
  write_dat(file, D.data(1:2, :, :));
  for channel = [5 3]
    before = open_files();
    try
      eeg_getdatact(T, 'channel', channel);
      error('Expected a read error for channel %d', channel);
    catch err
      assert(strcmp(err.identifier, 'eeg_getdatact:ReadError'), err.message);
    end
    assert(isequal(open_files(), before));
  end
end

check_dat_channels(EEGep, open_files);
