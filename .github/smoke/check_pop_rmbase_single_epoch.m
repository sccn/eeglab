% Single-epoch baseline removal uses event-relative times when EEG.etc.oneepoch is valid

assert(~isfield(EEG.etc, 'oneepoch'));
assert(isempty(eeg_epochtimes(EEG)));

SRC160 = EEG;
SRC160.srate = 160;
SRC160.times = [];
SRC160 = eeg_checkset(SRC160);
sources = {EEG, SRC160};

for iSrc = 1:length(sources)
  SRC = sources{iSrc};
  TWO = pop_epoch(SRC, {'square'}, [-0.25 0.5], 'eventindices', [1 4]);
  assert(~isfield(TWO.etc, 'oneepoch'));
  assert(isequal(eeg_epochtimes(TWO), TWO.times));

  ONE1 = pop_epoch(SRC, {'square'}, [-0.25 0.5], 'eventindices', 1);
  ONE2 = pop_select(TWO, 'trial', 1);

  [tmpDir, tmpBase] = fileparts(tempname);
  setFile = [tmpBase '.set'];
  fdtFile = [tmpBase '.fdt'];
  try
    pop_saveset(ONE1, 'filename', setFile, 'filepath', tmpDir);
    ONE3 = pop_loadset('filename', setFile, 'filepath', tmpDir);
  catch err
    if exist(fullfile(tmpDir, setFile), 'file'), delete(fullfile(tmpDir, setFile)); end
    if exist(fullfile(tmpDir, fdtFile), 'file'), delete(fullfile(tmpDir, fdtFile)); end
    rethrow(err);
  end
  if exist(fullfile(tmpDir, setFile), 'file'), delete(fullfile(tmpDir, setFile)); end
  if exist(fullfile(tmpDir, fdtFile), 'file'), delete(fullfile(tmpDir, fdtFile)); end

  producers = {ONE1, ONE2, ONE3};
  windows = {[-200 0], [100 300], []};
  for iProd = 1:length(producers)
    ONE = producers{iProd};
    assert(ONE.trials == 1);
    assert(ONE.xmin == 0);
    assert(ONE.times(1) == 0);
    assert(isequal(eeg_epochtimes(ONE), TWO.times));
    for iWin = 1:length(windows)
      REFB = pop_rmbase(TWO, windows{iWin});
      OUTB = pop_rmbase(ONE, windows{iWin});
      assert(isequal(OUTB.data, REFB.data(:, :, 1)));
    end
  end
end

% Epoch starting after the event ([0.0625 0.5])
TWOpos = pop_epoch(EEG, {'square'}, [0.0625 0.5], 'eventindices', [1 4]);
ONEpos = pop_epoch(EEG, {'square'}, [0.0625 0.5], 'eventindices', 1);
assert(ONEpos.trials == 1 && ONEpos.xmin == 0 && ONEpos.times(1) == 0);
assert(isequal(eeg_epochtimes(ONEpos), TWOpos.times));
Apos = pop_rmbase(TWOpos, [100 300]);
Bpos = pop_rmbase(ONEpos, [100 300]);
assert(isequal(Bpos.data, Apos.data(:, :, 1)));
AposAll = pop_rmbase(TWOpos, []);
BposAll = pop_rmbase(ONEpos, []);
assert(isequal(BposAll.data, AposAll.data(:, :, 1)));

% pop_select that crops time and selects one trial in the same call
TWO = pop_epoch(EEG, {'square'}, [-0.25 0.5], 'eventindices', [1 4]);
TWOcrop = pop_select(TWO, 'time', [-0.125 0.375]);
ONEcrop = pop_select(TWO, 'time', [-0.125 0.375], 'trial', 1);
assert(ONEcrop.trials == 1 && ONEcrop.xmin == 0 && ONEcrop.times(1) == 0);
assert(isequal(eeg_epochtimes(ONEcrop), TWOcrop.times));
Acrop = pop_rmbase(TWOcrop, [-100 0]);
Bcrop = pop_rmbase(ONEcrop, [-100 0]);
assert(isequal(Bcrop.data, Acrop.data(:, :, 1)));

% Errors: range outside epoch and range strictly between two samples
ONE = pop_epoch(EEG, {'square'}, [-0.25 0.5], 'eventindices', 1);
badSets = {ONE, ONE, ONE, TWO, EEG};
badRanges = {[-300 0], [0 600], [1 5], [1 5], [1 5]};
for iBad = 1:length(badRanges)
  didErr = false;
  errMsg = '';
  try
    pop_rmbase(badSets{iBad}, badRanges{iBad});
  catch err
    didErr = true;
    errMsg = err.message;
  end
  assert(didErr && ~isempty(strfind(errMsg, 'Bad time range')));
end

% At 128 Hz, both endpoints of [0 7.8125] ms are samples.
rawTime = pop_rmbase(EEG, [0 7.8125]);
rawPts = pop_rmbase(EEG, [], 1:2);
assert(isequal(rawTime.data, rawPts.data));
twoTime = pop_rmbase(TWO, [0 7.8125]);
twoPts = pop_rmbase(TWO, [], 33:34);
assert(isequal(twoTime.data, twoPts.data));
rawAll = pop_rmbase(EEG, []);
rawAllPts = pop_rmbase(EEG, [], 1:EEG.pnts);
assert(isequal(rawAll.data, rawAllPts.data));

% Invalidation cases: eeg_epochtimes returns [] and record is removed
CROP1 = pop_select(ONE, 'time', [0.1 0.4]);
CROP2 = ONE;
CROP2.data = CROP2.data(:, 1:80);
CROP2.pnts = 80;
CROP2 = eeg_checkset(CROP2);

RS1 = pop_resample(pop_resample(ONE, 64), 128);
ONEnoev = ONE;
ONEnoev.event = [];
ONEnoev.urevent = [];
RS2 = pop_resample(pop_resample(ONEnoev, 64), 128);

CAT = pop_mergeset(ONE, ONE);
CATCUT1 = pop_select(CAT, 'point', [1 96]);
CATCUT2 = eeg_eegrej(CAT, [97 192]);
REJ = eeg_eegrej(ONE, [10 20]);

BND = ONE;
BND.event(end+1) = ONE.event(1);
BND.event(end).type = 'boundary';
BND.event(end).latency = 10.5;
BND = eeg_checkset(BND);

E2C = eeg_epoch2continuous(ONE);

invalidSets = {CROP1, CROP2, RS1, RS2, CAT, CATCUT1, CATCUT2, REJ, BND, E2C};
for iInv = 1:length(invalidSets)
  INV = invalidSets{iInv};
  assert(isempty(eeg_epochtimes(INV)));
  assert(~isfield(INV.etc, 'oneepoch'));
end

% After invalidation, time range counts from the first sample as on develop
for iFallback = 1:2
  if iFallback == 1, FB = CATCUT1; else, FB = RS2; end
  didErr = false;
  try
    pop_rmbase(FB, [-200 0]);
  catch
    didErr = true;
  end
  assert(didErr);
  OUTfb = pop_rmbase(FB, [100 300]);
  ptsFb = find(FB.times >= 100 & FB.times <= 300);
  assert(isequal(ptsFb, 14:39));
  REFfb = pop_rmbase(FB, [], ptsFb);
  assert(isequal(OUTfb.data, REFfb.data));
end

% Record survives channel removal
NOCH = pop_select(ONE, 'nochannel', 1);
assert(isequal(eeg_epochtimes(NOCH), TWO.times));
OUTnoch = pop_rmbase(NOCH, [-200 0]);
REFtwo = pop_rmbase(TWO, [-200 0]);
assert(isequal(OUTnoch.data, REFtwo.data(2:end, :, 1)));

% pointrange is unchanged
OUTpts = pop_rmbase(ONE, [], 10:20);
TWOpts = pop_rmbase(TWO, [], 10:20);
refPts = ONE.data - repmat(mean(double(ONE.data(:, 10:20)), 2), [1 ONE.pnts 1]);
assert(isequal(OUTpts.data, refPts));
assert(isequal(OUTpts.data, TWOpts.data(:, :, 1)));
