% First window of pop_chanedit(EEG) must preserve stored fiducials without adding new ones.
if exist('OCTAVE_VERSION', 'builtin')
  fprintf('Skipping check_pop_chanedit_first_window on Octave (no timer)\n');
else
  close all;
  tmpDir = tempname;
  mkdir(tmpDir);
  cleanupDir = onCleanup(@() rmdir(tmpDir, 's'));

  locsFile = fullfile(tmpDir, 'three.locs');
  fid = fopen(locsFile, 'w');
  fprintf(fid, '1 -45 0.3 C3\n2 45 0.3 C4\n3 0 0.5 Nz\n');
  fclose(fid);

  sfpFile = fullfile(tmpDir, 'five.sfp');
  fid = fopen(sfpFile, 'w');
  fprintf(fid, 'fidnz\t0\t9.07\t-2.36\n');
  fprintf(fid, 'fidt9\t-6.71\t0.04\t-3.25\n');
  fprintf(fid, 'fidt10\t6.71\t0.04\t-3.25\n');
  fprintf(fid, 'C3\t-5.48\t0.28\t6.38\n');
  fprintf(fid, 'C4\t5.48\t0.28\t6.38\n');
  fclose(fid);

  baseEEG = eeg_emptyset;
  sample = pop_loadset('filename', 'eeglab_data.set', 'filepath', 'sample_data/');
  baseEEG.data = sample.data(1:2, 1:100);
  baseEEG.nbchan = 2;
  baseEEG.pnts = 100;
  baseEEG.trials = 1;
  baseEEG.srate = sample.srate;
  baseEEG.xmax = (baseEEG.pnts - 1) / baseEEG.srate;
  baseEEG.chanlocs = struct('labels', {'C3', 'C4'});

  % Keep X = 85 with theta empty. EEGPrep bb806676 skips lookup for this
  % input (sccn/eegprep#2082). Comparing direct lookup and import calls
  % does not cover Cancel or history replay (sccn/eegprep#2083).
  nzEEG = baseEEG;
  nzEEG.chaninfo.nodatchans = struct('labels', 'Nz', 'X', 85, 'theta', [], 'datachan', 0);

  coordFields = {'labels', 'theta', 'radius', 'X', 'Y', 'Z', 'sph_theta', 'sph_phi', 'sph_radius'};

  % 1. Lookup, Nz stored: 3 channels (2 data) in editor, 1 nodatchan after Ok.
  EEG = nzEEG;
  ctl1 = answer_chanedit_windows(locsFile, 'lookup');
  [win1, ~, ~, com1] = pop_chanedit(EEG);
  ctl1.stop();
  st1 = ctl1.state();
  clear ctl1;
  assert(~st1.timedOut && st1.lookupDone && st1.editorDone && ~st1.askedQuestion, ...
    sprintf('case1: to=%d lk=%d ed=%d q=%d', st1.timedOut, st1.lookupDone, st1.editorDone, st1.askedQuestion));
  assert(numel(st1.editorChans) == 3 && sum([st1.editorChans.datachan] == 1) == 2);
  assert(numel(win1.chanlocs) == 2 && numel(win1.chaninfo.nodatchans) == 1);
  EEG = nzEEG;
  eval(com1);
  hist1 = EEG;
  cli1 = pop_chanedit(nzEEG, 'lookup', locsFile);
  for f = coordFields
    assert(isequaln({win1.chanlocs.(f{1})}, {hist1.chanlocs.(f{1})}));
    assert(isequaln({win1.chanlocs.(f{1})}, {cli1.chanlocs.(f{1})}));
  end
  assert(isequaln(win1.chaninfo.nodatchans, hist1.chaninfo.nodatchans));
  assert(isequaln(win1.chaninfo.nodatchans, cli1.chaninfo.nodatchans));

  % 2. Import of .sfp with 3 fiducials: 5 channels (2 data) in editor, 3 nodatchans after Ok.
  EEG = nzEEG;
  ctl2 = answer_chanedit_windows(sfpFile, 'import');
  [win2, ~, ~, com2] = pop_chanedit(EEG);
  ctl2.stop();
  st2 = ctl2.state();
  clear ctl2;
  assert(~st2.timedOut && st2.lookupDone && st2.editorDone && ~st2.askedQuestion, ...
    sprintf('case2: to=%d lk=%d ed=%d q=%d nch=%d', st2.timedOut, st2.lookupDone, st2.editorDone, st2.askedQuestion, numel(st2.editorChans)));
  assert(numel(st2.editorChans) == 5 && sum([st2.editorChans.datachan] == 1) == 2);
  assert(numel(win2.chanlocs) == 2 && numel(win2.chaninfo.nodatchans) == 3);
  EEG = nzEEG;
  eval(com2);
  hist2 = EEG;
  cli2 = pop_chanedit(nzEEG, 'load', sfpFile);
  for f = coordFields
    assert(isequaln({win2.chanlocs.(f{1})}, {hist2.chanlocs.(f{1})}));
    assert(isequaln({win2.chanlocs.(f{1})}, {cli2.chanlocs.(f{1})}));
  end
  assert(isequaln(win2.chaninfo.nodatchans, hist2.chaninfo.nodatchans));
  assert(isequaln(win2.chaninfo.nodatchans, cli2.chaninfo.nodatchans));

  % 3. Cancel lookup, then Ok in editor, Nz stored: 3 channels (2 data), no count question, 1 nodatchan.
  EEG = nzEEG;
  ctl3 = answer_chanedit_windows('', 'cancel');
  win3 = pop_chanedit(EEG);
  ctl3.stop();
  st3 = ctl3.state();
  clear ctl3;
  assert(~st3.timedOut && st3.lookupDone && st3.editorDone && ~st3.askedQuestion, ...
    sprintf('case3: to=%d lk=%d ed=%d q=%d', st3.timedOut, st3.lookupDone, st3.editorDone, st3.askedQuestion));
  assert(numel(st3.editorChans) == 3 && sum([st3.editorChans.datachan] == 1) == 2);
  assert(numel(win3.chanlocs) == 2 && numel(win3.chaninfo.nodatchans) == 1);
  assert(strcmp(win3.chaninfo.nodatchans(1).labels, 'Nz'));

  % 4. Lookup, no fiducial stored: 2 channels (2 data) in editor, 0 nodatchans after Ok.
  EEG = baseEEG;
  ctl4 = answer_chanedit_windows(locsFile, 'lookup');
  [win4, ~, ~, com4] = pop_chanedit(EEG);
  ctl4.stop();
  st4 = ctl4.state();
  clear ctl4;
  assert(~st4.timedOut && st4.lookupDone && st4.editorDone && ~st4.askedQuestion, ...
    sprintf('case4: to=%d lk=%d ed=%d q=%d', st4.timedOut, st4.lookupDone, st4.editorDone, st4.askedQuestion));
  assert(numel(st4.editorChans) == 2 && sum([st4.editorChans.datachan] == 1) == 2);
  assert(numel(win4.chanlocs) == 2 && isempty(win4.chaninfo.nodatchans));
  EEG = baseEEG;
  eval(com4);
  hist4 = EEG;
  cli4 = pop_chanedit(baseEEG, 'lookup', locsFile);
  for f = coordFields
    assert(isequaln({win4.chanlocs.(f{1})}, {hist4.chanlocs.(f{1})}));
    assert(isequaln({win4.chanlocs.(f{1})}, {cli4.chanlocs.(f{1})}));
  end
  assert(isequaln(win4.chaninfo.nodatchans, hist4.chaninfo.nodatchans));
  assert(isequaln(win4.chaninfo.nodatchans, cli4.chaninfo.nodatchans));

  % 5. Without locations, the first window defaults to importing the file.
  noLocs = nzEEG;
  noLocs.chanlocs = [];
  EEG = noLocs;
  ctl5 = answer_chanedit_windows(sfpFile, 'default');
  [win5, ~, ~, com5] = pop_chanedit(EEG);
  ctl5.stop();
  st5 = ctl5.state();
  clear ctl5;
  assert(~st5.timedOut && st5.lookupDone && st5.editorDone && ~st5.askedQuestion);
  assert(numel(st5.editorChans) == 5 && sum([st5.editorChans.datachan] == 1) == 2);
  EEG = noLocs;
  eval(com5);
  assert(isequaln(win5.chaninfo.nodatchans, EEG.chaninfo.nodatchans));
  assert(isequaln(win5.chaninfo.nodatchans, cli2.chaninfo.nodatchans));

  % 6. A blank answer leaves only the placeholder E1 as data. Nz stays separate.
  ctl6 = answer_chanedit_windows('', 'default');
  pop_chanedit(noLocs);
  ctl6.stop();
  st6 = ctl6.state();
  clear ctl6;
  assert(~st6.timedOut && st6.lookupDone && st6.editorDone && st6.askedQuestion);
  assert(isequal({st6.editorChans.labels}, {'E1', 'Nz'}));
  assert(isequal([st6.editorChans.datachan], [1 0]));
end
