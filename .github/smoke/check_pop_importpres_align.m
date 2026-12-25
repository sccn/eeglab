% Presentation log events replace the existing events and are aligned on them.
% testpres.log is TEST.LOG of the EEGLAB tutorial. oldLat holds the 6 event
% latencies of the matching recording TEST.SMA (250 Hz, 64939 samples).
logFile = fullfile('sample_data', 'test_data', 'testpres.log');
oldLat = [10789 21315 31375 41902 51962 62489];
EEGp = eeg_emptyset;
EEGp.srate = 250;
EEGp.data = zeros(1, 64939, 'single');
EEGp.nbchan = 1;
EEGp.pnts = 64939;
EEGp.trials = 1;
EEGp.xmin = 0;
for iEv = 1:length(oldLat)
  EEGp.event(iEv).type = 1;
  EEGp.event(iEv).latency = oldLat(iEv);
end
EEGp = eeg_checkset(EEGp, 'eventconsistency');
% 'optimalign' 'off' avoids fminsearch, which fails in Octave (importevent.m).
% Without alignment the log events are about 763 samples early.
EEGo = pop_importpres(EEGp, logFile, 'code', 'time', 'none', 0, 'optimalign', 'off');
assert(length(EEGo.event) == 6);
assert(isequal({EEGo.event.type}, {'close' 'open' 'close' 'open' 'close' 'open'}));
assert(max(abs([EEGo.event.latency] - oldLat)) < 3);
% an 'append' given by the caller is obeyed
EEGo = pop_importpres(EEGp, logFile, 'code', 'time', 'none', 0, 'optimalign', 'off', 'append', 'yes');
assert(length(EEGo.event) == 12);
% no existing event: no alignment, times of the log file (400987 * 1e-4 s * 250 Hz + 1)
EEGn = EEGp;
EEGn.event = [];
EEGn.urevent = [];
EEGo = pop_importpres(EEGn, logFile, 'code', 'time', 'none', 0);
assert(length(EEGo.event) == 6);
assert(abs(EEGo.event(1).latency - 10025.675) < 1e-6);
% MATLAB only: default options, as in the tutorial (sampling rate adjusted with fminsearch)
if ~exist('OCTAVE_VERSION', 'builtin')
  EEGo = pop_importpres(EEGp, logFile);
  assert(length(EEGo.event) == 6);
  assert(max(abs([EEGo.event.latency] - oldLat)) < 1);
end
