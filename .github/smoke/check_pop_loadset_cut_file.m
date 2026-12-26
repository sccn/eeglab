% A flat .set file cut exactly between fields can still be a valid MAT file.
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
E = eeg_emptyset;
E.data = single([1 2 3 4; 5 6 7 8]);
E.nbchan = 2;
E.pnts = 4;
E.trials = 1;
E.srate = 100;
E.xmax = .03;
E.times = [0 10 20 30];
E.chanlocs = struct('labels', {'Cz', 'Pz'});
E.event = struct('type', 'stim', 'latency', 2);
E = eeg_checkset(E);
names = fieldnames(E);

for version = {'-v6', '-v7'}
  file = fullfile(folder, ['whole' version{1} '.set']);
  % Give the field order explicitly because Octave otherwise sorts the names.
  save(file, version{1}, '-struct', 'E', names{:});
  for mode = {'all', 'info'}
    loaded = pop_loadset('filename', file, 'loadmode', mode{1});
    assert(isequal(eeg_getdatact(loaded), E.data));
    assert(isequal({loaded.chanlocs.labels}, {'Cz', 'Pz'}));
    assert(numel(loaded.event) == 1 && strcmp(loaded.event.type, 'stim'));
    assert(loaded.event.latency == 2 && strcmp(loaded.saved, 'justloaded'));
  end

  % Skip the header, then each 8 byte tag and its payload (little endian).
  fid = fopen(file, 'rb');
  bytes = fread(fid, Inf, '*uint8');
  fclose(fid);
  offsets = zeros(1, numel(names) + 1);
  offsets(1) = 128;
  for k = 1:numel(names)
    n = offsets(k);
    offsets(k+1) = n + 8 + double(typecast(bytes(n+5:n+8), 'uint32'));
  end
  assert(offsets(end) == numel(bytes));

  fields = {'chanlocs', 'event'};
  for k = 1:numel(fields)
    cut = fullfile(folder, ['cut' num2str(k) version{1} '.set']);
    index = find(strcmp(names, fields{k}));
    fid = fopen(cut, 'wb');
    fwrite(fid, bytes(1:offsets(index)), 'uint8');
    fclose(fid);
    partial = load('-mat', cut);
    assert(isequal(sort(fieldnames(partial)), sort(names(1:index-1))));
    for mode = {'all', 'info'}
      try
        pop_loadset('filename', cut, 'loadmode', mode{1});
      catch err
        assert(strcmp(err.identifier, 'EEGLAB:pop_loadset:incomplete'));
        assert(~isempty(strfind(err.message, cut)));
        assert(~isempty(strfind(err.message, strjoin(fields(k:end), ', '))));
        continue
      end
      error('pop_loadset accepted %s in %s mode', cut, mode{1});
    end
  end

  E2 = E;
  E2.chanlocs = [];
  E2.event = [];
  save(file, version{1}, '-struct', 'E2');
  loaded = pop_loadset(file);
  assert(isempty(loaded.chanlocs) && isempty(loaded.event));

  E2 = rmfield(E, {'times', 'event'});
  save(file, version{1}, '-struct', 'E2');
  pop_loadset(file);
  EEG = rmfield(E, 'event');
  save(file, version{1}, 'EEG');
  pop_loadset(file);
end
if ismatlab
  E2 = rmfield(E, 'event');
  save(file, '-v7.3', '-struct', 'E2');
  pop_loadset(file);
end
clear cleanup
