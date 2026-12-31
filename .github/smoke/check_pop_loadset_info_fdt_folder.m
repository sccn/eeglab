% An info load must find the samples beside the header, even off the path.
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
other = fullfile(folder, 'other');
mkdir(other);
source = {'filename', 'two.set', 'filepath', folder};
pop_saveset(EEG, source{:}, 'savemode', 'twofiles');
lastwarn('');
output = evalc('info = pop_loadset(source{:}, ''loadmode'', ''info'');');
assert(strcmp(info.data, 'two.fdt'));
assert(isempty(strfind([output lastwarn], '.fdt file not found')));
assert(isequal(eeg_getdatact(info), EEG.data));
info = pop_loadset('filename', fullfile(folder, 'two.set'), 'loadmode', 'info');
assert(strcmp(info.data, 'two.fdt'));

% Read the original samples before changing names or replacing the source.
eeglab_options;
restoreOption = onCleanup(@() pop_editoptions('option_savetwofiles', option_savetwofiles));
for setting = [0 1]
  pop_editoptions('option_savetwofiles', setting);
  eeglab_options;
  assert(option_savetwofiles == setting);
  for mode = {'twofiles', 'onefile'}
    for overwrite = [false true]
      pop_saveset(EEG, source{:}, 'savemode', 'twofiles');
      info = pop_loadset(source{:}, 'loadmode', 'info');
      target = {'filename', 'new.set', 'filepath', other};
      if overwrite
        target = source;
      end
      pop_saveset(info, target{:}, 'savemode', mode{1});
      loaded = pop_loadset(target{:});
      assert(isequal(loaded.data, EEG.data));
    end
  end
end
clear restoreOption

% A file elsewhere on the path must not hide a missing sample file.
pop_saveset(EEG, source{:}, 'savemode', 'twofiles');
copyfile(fullfile(folder, 'two.set'), other);
addpath(folder);
restorePath = onCleanup(@() rmpath(folder));
% Octave can replace lastwarn with a backtrace warning during the load.
missing = {'filename', 'two.set', 'filepath', other};
output = evalc('info = pop_loadset(missing{:}, ''loadmode'', ''info'');');
assert(~isempty(strfind(output, '.fdt file not found')));
assert(strcmp(info.data, 'in set file'));
clear restorePath
clear cleanup
