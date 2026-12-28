% Build legacy files independently of pop_saveset, then check both save paths.
original = EEG;
for sample = {original, EEGep}
  EEG = sample{1};
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  data = single(EEG.data);
  EEG.data = 'legacy.dat';
  EEG.datfile = EEG.data;
  datpath = fullfile(folder, EEG.datfile);
  fid = fopen(datpath, 'w', 'ieee-le');
  assert(fid ~= -1);
  fwrite(fid, reshape(data, EEG.nbchan, [])', 'float32');
  fclose(fid);
  save(fullfile(folder, 'legacy.set'), 'EEG', '-v6');

  IN = pop_loadset('filename', 'legacy.set', 'filepath', folder);
  assert(isequal(single(IN.data), data));
  IN.data = IN.data * 2;
  IN.saved = 'no';
  expected = data * 2;
  OUT = pop_saveset(IN, 'savemode', 'resave');
  assert(isequal(single(OUT.data(:)), expected(:)));

  fid = fopen(datpath, 'r', 'ieee-le');
  assert(fid ~= -1);
  raw = fread(fid, [EEG.pnts*EEG.trials EEG.nbchan], 'float32=>single')';
  fclose(fid);
  assert(isequal(raw(:), expected(:)));
  reloaded = pop_loadset('filename', 'legacy.set', 'filepath', folder);
  assert(isequal(single(reloaded.data), expected));
  clear cleanup
end
EEG = original;
