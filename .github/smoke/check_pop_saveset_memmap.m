if ismatlab
  check_memmap_saves({ EEG, EEGep });
end

function check_memmap_saves(datasets)
  folder = tempname;
  mkdir(folder);
  removeFolder = onCleanup(@() rmdir(folder, 's'));
  oldTemp = getenv('TEMP');
  restoreTemp = onCleanup(@() setenv('TEMP', oldTemp));
  setenv('TEMP', folder);
  optionsFolder = tempname;
  mkdir(optionsFolder);
  removeOptions = onCleanup(@() remove_options(optionsFolder));
  addpath(optionsFolder, '-begin');

  for twofiles = 0:1
    options = fopen(fullfile(optionsFolder, 'eeglab_options.m'), 'w');
    fprintf(options, ['eeg_optionsbackup;\noption_memmapdata = 1;\n' ...
                      'option_savetwofiles = %d;\noption_savematlab = ~option_savetwofiles;\n'], twofiles);
    fclose(options);
    clear eeglab_options;
    rehash;
    for index = 1:length(datasets)
      datasetFolder = tempname(folder);
      mkdir(datasetFolder);
      check_dataset(datasets{index}, datasetFolder, twofiles);
    end
  end
end

function check_dataset(EEG, folder, twofiles)
  expected = single(EEG.data);
  realfile = fullfile(folder, 'real.fdt');
  copiedFile = fullfile(folder, 'copy.fdt');
  save_twofiles(EEG, 'real.set', folder);
  originalBytes = read_bytes(realfile);

  mapped = load_mapped('real.set', folder);
  mapped.setname = 'Second';
  mapped.saved = 'no';
  [resaved, com] = pop_saveset(mapped, 'savemode', 'resave');
  assert(strcmp(com, 'EEG = pop_saveset( EEG, ''savemode'',''resave'');'));
  assert(strcmp(resaved.saved, 'justloaded'));
  assert(isequal(resaved.data(:,:,:), expected));
  assert(isequal(read_bytes(realfile), originalBytes));
  header = read_header('real.set', folder);
  if twofiles
    assert(strcmp(header.data, 'real.fdt') && strcmp(header.datfile, 'real.fdt'));
  else
    assert(isequal(header.data, expected) && isempty(header.datfile));
  end
  loaded = pop_loadset('real.set', folder);
  assert(strcmp(loaded.setname, 'Second'));
  assert(isequal(loaded.data(:,:,:), expected));

  % A resave with the one-file preference embeds the data in the header.
  % Start from an external-data header again for the mapped Save As checks.
  save_twofiles(loaded, 'real.set', folder);
  mapped = load_mapped('real.set', folder);
  copied = save_twofiles(mapped, 'copy.set', folder);
  assert(all(cellfun(@isfile, { realfile, copiedFile, fullfile(folder, 'real.set'), fullfile(folder, 'copy.set') })));
  assert(isequal(read_bytes(realfile), originalBytes));
  assert(isequal(read_bytes(copiedFile), originalBytes));
  assert(isequal(mapped.data(1,1), expected(1,1)));
  assert(isa(copied.data, 'mmo') && strcmp(copied.data.dataFile, copiedFile));
  for name = { 'real.set', 'copy.set' }
    loaded = load_mapped(name{1}, folder);
    assert(isequal(loaded.data(:,:,:), expected));
  end

  for filepath = { [folder filesep], '.' }
    save_twofiles(EEG, 'real.set', folder);
    mapped = load_mapped('real.set', folder);
    mapped.filepath = filepath{1};
    mapped.saved = 'no';
    oldFolder = pwd;
    restoreFolder = onCleanup(@() cd(oldFolder));
    cd(folder);
    pop_saveset(mapped, 'savemode', 'resave');
    clear restoreFolder;
    read_header('real.set', folder);
    assert(isequal(read_bytes(realfile), originalBytes));
  end

  save_twofiles(EEG, 'real.set', folder);
  mapped = load_mapped('real.set', folder);
  changed = expected;
  changed(1) = changed(1) + 1;
  mapped.data(1,1) = changed(1);
  temporaryFile = mapped.data.dataFile;
  [~, name] = fileparts(temporaryFile);
  assert(isfile(temporaryFile) && strncmp(name, 'memapdata_', 10));
  mapped.saved = 'no';
  pop_saveset(mapped, 'savemode', 'resave');
  read_header('real.set', folder);
  assert(~isfile(temporaryFile));
  loaded = pop_loadset('real.set', folder);
  assert(isequal(loaded.data(:,:,:), changed));
  bytes = read_bytes(realfile);
  assert(isequal(typecast(bytes(:), 'single'), changed(:)));

  save_twofiles(EEG, 'real.set', folder);
  resaved.setname = 'Third';
  resaved.saved = 'no';
  again = pop_saveset(resaved, 'savemode', 'resave');
  read_header('real.set', folder);
  assert(isequal(again.data(:,:,:), expected));
  loaded = pop_loadset('real.set', folder);
  assert(strcmp(loaded.setname, 'Third') && isequal(loaded.data(:,:,:), expected));

  save_twofiles(EEG, 'real.set', folder);
  for name = { 'one.set', 'real.set' }
    mapped = load_mapped('real.set', folder);
    saved = pop_saveset(mapped, 'filename', name{1}, 'filepath', folder, 'savemode', 'onefile');
    header = read_header(name{1}, folder);
    assert(isequal(saved.data, expected) && isequal(header.data, expected));
    loaded = pop_loadset(name{1}, folder);
    assert(isequal(loaded.data, expected));
    assert(~isfile(fullfile(folder, strrep(name{1}, '.set', '.fdt'))));
  end
end

function EEG = save_twofiles(EEG, name, folder)
  EEG = pop_saveset(EEG, 'filename', name, 'filepath', folder, 'savemode', 'twofiles');
  read_header(name, folder);
end

function EEG = load_mapped(name, folder)
  EEG = pop_loadset(name, folder);
  assert(isa(EEG.data, 'mmo'), 'The dataset must load as memory mapped data.');
end

function header = read_header(name, folder)
  header = load('-mat', fullfile(folder, name));
  if isfield(header, 'EEG'), header = header.EEG; end
  assert(~isa(header.data, 'mmo'), 'The .set must store samples or a sidecar name.');
end

function bytes = read_bytes(file)
  fid = fopen(file, 'rb');
  assert(fid >= 0, 'Could not read %s', file);
  closeFile = onCleanup(@() fclose(fid));
  bytes = fread(fid, Inf, '*uint8');
end

function remove_options(folder)
  rmpath(folder);
  clear eeglab_options;
  rmdir(folder, 's');
  rehash;
end
