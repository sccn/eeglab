% Save options to real files under isolated home folders.
if ~ispc
  icadefs;
  if ~isempty(EEGOPTION_PATH)
    fprintf('Skipping the options symlink check because EEGOPTION_PATH overrides HOME.\n');
    return
  end

  oldDir = pwd;
  oldHome = getenv('HOME');
  oldPath = path;
  root = tempname;
  mkdir(root);
  cleanupDir = onCleanup(@() rmdir(root, 's'));
  cleanupHome = onCleanup(@() setenv('HOME', oldHome));
  cleanupPath = onCleanup(@() path(oldPath));
  testError = [];

  try
    homeDir = fullfile(root, 'linked');
    mkdir(fullfile(homeDir, 'store'));
    optionsFile = fullfile(homeDir, 'eeg_options.m');
    target = fullfile(homeDir, 'store', 'eeg_options.m');
    assert(system(sprintf('ln -s store/eeg_options.m "%s"', optionsFile)) == 0);
    setenv('HOME', homeDir);
    pop_editoptions('option_single', 0);
    assert(system(sprintf('test -L "%s"', optionsFile)) == 0, ...
           'Saving options replaced the symbolic link.');
    assert(~isempty(strfind(fileread(target), 'option_single = 0 ;')));

    homeDir = fullfile(root, 'new');
    mkdir(homeDir);
    optionsFile = fullfile(homeDir, 'eeg_options.m');
    setenv('HOME', homeDir);
    pop_editoptions('option_single', 0);
    assert(system(sprintf('test -f "%s" && test ! -L "%s"', optionsFile, optionsFile)) == 0);
    assert(~isempty(strfind(fileread(optionsFile), 'option_single = 0 ;')));

    homeDir = fullfile(root, 'missing');
    mkdir(homeDir);
    link = fullfile(homeDir, 'eeg_options.m');
    assert(system(sprintf('ln -s missing/eeg_options.m "%s"', link)) == 0);
    setenv('HOME', homeDir);
    pathBeforeSave = path;
    message = '';
    try
      pop_editoptions('option_single', 0);
    catch err
      message = err.message;
    end
    assert(~isempty(strfind(message, 'File writing error')));
    assert(~isempty(strfind(message, 'EEGOPTION_PATH')));
    assert(strcmp(path, pathBeforeSave), 'A failed save changed the MATLAB path.');
    assert(system(sprintf('test -L "%s"', link)) == 0);
    assert(~isfolder(fullfile(homeDir, 'missing')));

    [status, uid] = system('id -u');
    assert(status == 0);
    if strcmp(strtrim(uid), '0')
      fprintf('Skipping the read-only options check as root.\n');
    else
      homeDir = fullfile(root, 'readonly');
      mkdir(homeDir);
      readonlyFile = fullfile(homeDir, 'eeg_options.m');
      copyfile(which('eeg_optionsbackup.m'), readonlyFile);
      original = fileread(readonlyFile);
      assert(system(sprintf('chmod 444 "%s"', readonlyFile)) == 0);
      setenv('HOME', homeDir);
      message = '';
      try
        pop_editoptions('option_single', 0);
      catch err
        message = err.message;
      end
      assert(~isempty(strfind(message, 'Cannot write into option file')));
      assert(strcmp(fileread(readonlyFile), original), 'The read-only options file changed.');
    end
  catch err
    testError = err;
  end

  cd(oldDir);
  clear cleanupPath cleanupHome cleanupDir
  clear eeg_options
  if ~isempty(testError)
    rethrow(testError);
  end
end
