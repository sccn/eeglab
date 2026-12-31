% A refused two file save must preserve both the header and the samples.
if isunix
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  setfile = fullfile(folder, 'locked.set');
  fdtfile = fullfile(folder, 'locked.fdt');
  target = {'filename', 'locked.set', 'filepath', folder, 'savemode', 'twofiles'};
  for ver = {'6', '7.3'}
    for mode = {'444', '200'}
      for savemode = {'twofiles', 'resave'}
        second = pop_saveset(EEG, target{:}, 'version', ver{1});
        fid = fopen(setfile, 'rb');
        setbytes = fread(fid, Inf, '*uint8');
        fclose(fid);
        fid = fopen(fdtfile, 'rb');
        fdtbytes = fread(fid, Inf, '*uint8');
        fclose(fid);
        second.data = -second.data;
        second.setname = 'Second';
        second.saved = 'no';
        args = target;
        if strcmp(savemode{1}, 'resave'), args = {'savemode', 'resave'}; end

        assert(system(sprintf('chmod %s "%s"', mode{1}, setfile)) == 0);
        fid = fopen(setfile, 'r+');
        if fid ~= -1 % root can bypass the permissions
          fclose(fid);
          disp('Skipped: this user can open a protected file');
          system(sprintf('chmod 644 "%s"', setfile));
          continue;
        end
        failed = false;
        try
          pop_saveset(second, args{:}, 'version', ver{1});
        catch
          failed = true;
        end
        assert(system(sprintf('chmod 644 "%s"', setfile)) == 0);
        assert(failed);
        fid = fopen(setfile, 'rb');
        actual = fread(fid, Inf, '*uint8');
        fclose(fid);
        assert(isequal(actual, setbytes));
        fid = fopen(fdtfile, 'rb');
        actual = fread(fid, Inf, '*uint8');
        fclose(fid);
        assert(isequal(actual, fdtbytes));

        % The same save succeeds after restoring permissions.
        pop_saveset(second, args{:}, 'version', ver{1});
        loaded = pop_loadset('filename', 'locked.set', 'filepath', folder);
        assert(isequal(single(loaded.data), single(second.data)));
        assert(strcmp(loaded.setname, 'Second'));
      end
    end
  end

  assert(system(sprintf('ln -s nowhere.set "%s"', fullfile(folder, 'link.set'))) == 0);
  pop_saveset(EEG, 'filename', 'link.set', 'filepath', folder, 'savemode', 'twofiles');
  assert(exist(fullfile(folder, 'nowhere.set'), 'file') == 2);
  assert(exist(fullfile(folder, 'link.fdt'), 'file') == 2);

  mkdir(fullfile(folder, 'fold.set'));
  failed = false;
  try
    pop_saveset(EEG, 'filename', 'fold.set', 'filepath', folder, 'savemode', 'twofiles');
  catch
    failed = true;
  end
  assert(failed);
  assert(~exist(fullfile(folder, 'fold.fdt'), 'file'));
  clear cleanup
end
