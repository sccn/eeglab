% PAC rows are frequencies and columns are times, but times are output second.

% std_savedat needs datetime, which Octave lacks (#1340).
if exist('OCTAVE_VERSION', 'builtin')
  return
end

E = pop_select(EEGep, 'trial', 1:20);
E.filepath = tempname;
mkdir(E.filepath);
cleanup = onCleanup(@() rmdir(E.filepath, 's'));
E.filename = 'S1.set';
E.subject = 'S1';
E = eeg_checkset(E);
L = {E.chanlocs.labels};
opts = {'freqs', [20 40], 'freqphase', 10, 'nfreqs', 4, 'timesout', -200:50:1000};
channels = {'channels1', L(1), 'channels2', L(2)};

% Check the first computation and the subsequent read from each file.
for pass = 1:2
  [X, t, f, p] = std_pac(E, channels{:}, opts{:});
  chan = load('-mat', fullfile(E.filepath, 'S1.datpac'));
  assert(isequal(t, chan.times) && isequal(f, chan.freqs));
  assert(isequal(t([1 end]), [-203.125 1000]) && numel(t) == 25);
  assert(max(abs(f([1 end]) - [20 40])) < 1e-10 && numel(f) == 4);
  assert(isequal(size(X), [4 25]) && isequal(X, double(chan.chan1_2_pac)));
  assert(isequal(p.times, chan.times) && isequal(p.freqs, chan.freqs));

  [X, t, f, p] = std_pac(E, 'components1', [1 2], 'components2', 2, opts{:});
  comp = load('-mat', fullfile(E.filepath, 'S1.icapac'));
  assert(isequal(t, comp.times) && isequal(f, comp.freqs));
  assert(isequal(p.times, comp.times) && isequal(p.freqs, comp.freqs));
  assert(isequal(size(X), [2 1 4 25]));
  assert(isequal(squeeze(X(1,1,:,:)), double(comp.comp1_2_pac)));
  assert(isequal(squeeze(X(2,1,:,:)), double(comp.comp2_2_pac)));
end

% Range selection leaves the full axes in the fourth output.
[X, t, f, p] = std_pac(E, channels{:}, opts{:}, 'timerange', [0 500], 'freqrange', [24 33]);
ti = chan.times >= 0 & chan.times <= 500;
fi = chan.freqs >= 24 & chan.freqs <= 33;
assert(isequal(t, chan.times(ti)) && isequal(f, chan.freqs(fi)));
assert(isequal(size(X), [2 11]) && isequal(X, double(chan.chan1_2_pac(fi, ti))));
assert(isequal(p.times, chan.times) && isequal(p.freqs, chan.freqs));

STUDY.filename = 'S1.study';
STUDY.subject = {E.subject};
STUDY.datasetinfo.subject = E.subject;
STUDY.condition = {};
STUDY.group = {};
for k = 1:2
  STUDY.cluster(k).setinds = {1};
  STUDY.cluster(k).allinds = {k};
  STUDY.changrp(k).name = L{k};
  STUDY.changrp(k).setinds = {1};
  STUDY.changrp(k).allinds = {k};
end
STUDY = std_readpac(STUDY, E, channels{:}, 'forceread', 'on');
assert(isequal(STUDY.changrp(1).pactimes, chan.times));
assert(isequal(STUDY.changrp(1).pacfreqs, chan.freqs));
assert(isequal(STUDY.changrp(1).pacdata{2}{1,1}, double(chan.chan1_2_pac)));
STUDY = std_readpac(STUDY, E, 'clusters1', 1, 'clusters2', 2, 'forceread', 'on');
assert(isequal(STUDY.cluster(1).pactimes, comp.times));
assert(isequal(STUDY.cluster(1).pacfreqs, comp.freqs));
assert(isequal(STUDY.cluster(1).pacdata{2}{1,1}, double(comp.comp1_2_pac)));

% Reading without PAC settings left both files unchanged (#1354).
chanfile = fullfile(E.filepath, 'S1.datpac');
assert(isequaln(load('-mat', chanfile), chan));
assert(isequaln(load('-mat', fullfile(E.filepath, 'S1.icapac')), comp));

% The saved rmcomps and interp are used too. Marked values show a real read.
std_pac(E, channels{:}, opts{:}, 'rmcomps', 1, 'interp', E.chanlocs);
marked = load('-mat', chanfile);
marked.chan1_2_pac(1) = 12345;
std_savedat(chanfile, marked);
marked = load('-mat', chanfile);
STUDY = std_readpac(STUDY, E, channels{:}, 'forceread', 'on');
assert(isequal(STUDY.changrp(1).pacdata{2}{1,1}, double(marked.chan1_2_pac)));
assert(isequaln(load('-mat', chanfile), marked));

% A pair absent from the file is computed with the saved settings.
STUDY = std_readpac(STUDY, E, 'channels1', L(2), 'channels2', L(1), 'forceread', 'on');
ref = std_pac(E, 'channels1', L(2), 'channels2', L(1), opts{:}, ...
  'rmcomps', 1, 'interp', E.chanlocs, 'recompute', 'on');
assert(isequaln(STUDY.changrp(2).pacdata{1}{1,1}, ref));

% A setting from the caller, or a recomputation, does not use the saved ones.
for request = {{'freqphase', 6}, {'nfreqs', 6}, {'recompute', 'on'}}
  std_pac(E, channels{:}, opts{:}, 'recompute', 'on');
  STUDY = std_readpac(STUDY, E, channels{:}, 'forceread', 'on', request{1}{:});
  ref = std_pac(E, channels{:}, request{1}{:}, 'recompute', 'on');
  assert(isequaln(STUDY.changrp(1).pacdata{2}{1,1}, ref));
end

% PAC already in the STUDY does not hide new settings or a range.
range = {'timerange', [0 500], 'freqrange', [24 33]};
for mode = {{}, {'forceread', 'off'}}
  STUDY = std_readpac(STUDY, E, channels{:}, opts{:});
  for request = {[opts {'freqphase', 6}], range}
    STUDY = std_readpac(STUDY, E, channels{:}, mode{1}{:}, request{1}{:});
    [ref, t, f] = std_pac(E, channels{:}, 'savedparams', 'on', request{1}{:});
    assert(isequal(STUDY.changrp(1).pacdata{2}{1,1}, ref), 'PAC of the previous request');
    assert(isequal(STUDY.changrp(1).pactimes, t) && isequal(STUDY.changrp(1).pacfreqs, f));
  end
end
% Without the range, the whole axes come back. The STUDY is used on request only.
STUDY = std_readpac(STUDY, E, channels{:});
assert(isequal(size(STUDY.changrp(1).pacdata{2}{1,1}), [4 25]));
STUDY.changrp(1).pacdata{2}{1,1}(1) = 12345;
S = std_readpac(STUDY, E, channels{:}, 'forceread', 'off');
assert(S.changrp(1).pacdata{2}{1,1}(1) == 12345);

% Two subjects are joined only when their files have the same settings.
E2 = pop_select(EEGep, 'trial', 21:40);
E2.filepath = E.filepath;
E2.filename = 'S2.set';
E2.subject = 'S2';
ALL = [E eeg_checkset(E2)];
STUDY.subject = {'S1' 'S2'};
STUDY.datasetinfo = struct('subject', STUDY.subject);
for k = 1:2
  STUDY.changrp(k).setinds = {[1 2]};
  STUDY.changrp(k).allinds = {[k k]};
end
std_pac(ALL(1), channels{:}, opts{:}, 'recompute', 'on');
ref = std_pac(ALL(2), channels{:}, opts{:}, 'rmcomps', 1);
STUDY = std_readpac(STUDY, ALL, channels{:}, 'forceread', 'on');
assert(isequal(size(STUDY.changrp(1).pacdata{2}{1,1}), [4 25 2]));
assert(isequal(STUDY.changrp(1).pacdata{2}{1,1}(:,:,2), ref));
for other = {{'freqs', [10 30]}, {'freqphase', 6}}
  std_pac(ALL(2), channels{:}, opts{:}, other{1}{:});
  message = '';
  try
    std_readpac(STUDY, ALL, channels{:}, 'forceread', 'on');
  catch err
    message = err.message;
  end
  assert(~isempty(strfind(message, 'subject S2 has other settings')));
end
STUDY = std_readpac(STUDY, ALL, channels{:}, 'forceread', 'on', opts{:});
ref = std_pac(ALL(2), channels{:}, opts{:}, 'recompute', 'on');
assert(isequal(STUDY.changrp(1).pacdata{2}{1,1}(:,:,2), ref));

% The same settings on other epoch limits: a shift below one sample is read
% with the times of the first file, other times give an error.
long = ALL(2);
short = pop_select(long, 'time', [long.xmin 1.5]);
for shift = [0.001 0.5 0]
  if shift > 0, ALL(2) = long; else ALL(2) = eeg_checkset(short); end
  ALL(2).xmin = ALL(2).xmin + shift;
  ALL(2).xmax = ALL(2).xmax + shift;
  [~, t] = std_pac(ALL(1), channels{:}, opts{1:6}, 'recompute', 'on');
  [~, t2] = std_pac(ALL(2), channels{:}, opts{1:6}, 'recompute', 'on');
  assert(~isequal(t, t2));
  message = '';
  try
    S = std_readpac(STUDY, ALL, channels{:}, 'forceread', 'on');
    assert(isequal(S.changrp(1).pactimes, t));
  catch err
    message = err.message;
  end
  if shift == 0.001
    assert(isempty(message));
  else
    assert(~isempty(strfind(message, 'subject S2 has other times')));
  end
end
clear cleanup
