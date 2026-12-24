% Warn once per file only when text is lost in a v6 save.
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
warningId = 'EEGLAB:v6TextLoss';
args = {'filepath', folder, 'version', '6'};

lastwarn('', '');
sample = pop_saveset(EEG, 'filename', 'sample.set', args{:});
[~, id] = lastwarn;
assert(~strcmp(id, warningId));

if ismatlab
  name = char([26085 26412]);
  dataset = EEG;
  dataset.setname = name;
  dataset.event(1).type = name;
  dataset = eeg_checkset(dataset);
  lastwarn('', '');
  out = evalc('pop_saveset(dataset, ''filename'', ''text.set'', args{:});');
  [message, id] = lastwarn;
  assert(strcmp(id, warningId));
  assert(contains(message, fullfile(folder, 'text.set')));
  assert(contains(message, 'File > Save current dataset as'));
  assert(contains(message, 'pop_saveset with a filename'));
  assert(contains(message, '''recompute'', ''on'''));
  assert(numel(regexp(out, 'v6\s+file\s+format')) == 1);

  latin = EEG;
  latin.setname = ['caf' char(233)];
  latin = eeg_checkset(latin);
  lastwarn('', '');
  pop_saveset(latin, 'filename', 'latin.set', args{:});
  [~, id] = lastwarn;
  assert(~strcmp(id, warningId));
  loaded = pop_loadset('filename', 'latin.set', 'filepath', folder);
  assert(isequal(loaded.setname, latin.setname));

  lastwarn('', '');
  pop_saveset(dataset, 'filename', 'kept.set', 'filepath', folder, 'version', '7.3');
  [~, id] = lastwarn;
  assert(~strcmp(id, warningId));
  loaded = pop_loadset('filename', 'kept.set', 'filepath', folder);
  assert(isequal(double(loaded.setname), [26085 26412]));
  assert(isequal(loaded.event(1).type, name));

  % Check the end of each event label, even when other labels follow.
  dataset = EEG;
  dataset.event(1).type = ['Fu' char(223)];
  dataset = eeg_checkset(dataset);
  lastwarn('', '');
  pop_saveset(dataset, 'filename', 'event.set', args{:});
  [~, id] = lastwarn;
  assert(strcmp(id, warningId));

  % Some MATLAB versions throw on a surrogate pair and trigger the v7.3 fallback.
  dataset = EEG;
  dataset.setname = char([55357 56832]);
  dataset = eeg_checkset(dataset);
  lastwarn('', '');
  pop_saveset(dataset, 'filename', 'emoji.set', args{:});
  [~, id] = lastwarn;
  fid = fopen(fullfile(folder, 'emoji.set'), 'r');
  header = fread(fid, 10, '*char')';
  fclose(fid);
  assert(strcmp(id, warningId) == ~strcmp(header, 'MATLAB 7.3'));

  eeglab_options;
  [STUDY, ALLEEG] = std_editset([], sample, 'name', name, 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01'}});
  for k = 1:2
    expectWarning = option_saveversion6 && k == 1;
    if k == 1
      STUDY.name = name;
      trialType = char(26085);
    else
      STUDY.name = latin.setname;
      trialType = 'abc';
    end
    lastwarn('', '');
    pop_savestudy(STUDY, ALLEEG, 'filename', 'text.study', 'filepath', folder);
    [~, id] = lastwarn;
    assert(strcmp(id, warningId) == expectWarning);

    measure = struct('trialinfo', struct('type', trialType), 'labels', {{'a'}});
    lastwarn('', '');
    std_savedat(fullfile(folder, 't.daterp'), measure);
    [~, id] = lastwarn;
    assert(strcmp(id, warningId) == expectWarning);
  end

  EEGbig = EEG;
  EEGbig.event = repmat(EEG.event, 1, ceil(200000 / numel(EEG.event)));
  EEGbig.event = EEGbig.event(1:200000);
  timer = tic;
  lost = eeg_v6textwarning(EEGbig, 'x');
  elapsed = toc(timer);
  fprintf('v6 text check for 200000 events: %.3f s\n', elapsed);
  assert(~lost && elapsed < 2);
end
clear cleanup
