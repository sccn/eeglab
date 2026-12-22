function run_smoke()
  smokeDir = fileparts(mfilename('fullpath'));
  repoRoot = fileparts(fileparts(smokeDir));
  cd(repoRoot);
  eeglab('nogui');
  addpath(smokeDir);
  EEG = pop_loadset('filename', 'eeglab_data.set', 'filepath', 'sample_data/');
  EEG = eeg_checkset(EEG);
  assert(EEG.nbchan == size(EEG.data, 1));
  assert(EEG.pnts == size(EEG.data, 2));
  EEGep = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');

  listing = dir(fullfile(smokeDir, 'check_*.m'));
  [~, order] = sort({listing.name});
  listing = listing(order);
  assert(~isempty(listing), 'No smoke check files found in %s', smokeDir);
  for i = 1:length(listing)
    [~, checkName] = fileparts(listing(i).name);
    fprintf('Running %s\n', checkName);
    cd(repoRoot);
    lastwarn('');
    run_one_check(checkName, EEG, EEGep);
  end
end

function run_one_check(checkName_, EEG, EEGep) %#ok<INUSD>
  % Give each script a fresh workspace and keep relative paths at the repo root.
  eval(checkName_);
end
