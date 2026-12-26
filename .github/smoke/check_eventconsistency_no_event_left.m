% eeg_checkset must return the removal when no event is left
BASE = eeg_emptyset();
BASE.nbchan = 1; BASE.pnts = 100; BASE.trials = 1; BASE.srate = 100;
BASE.xmin = 0; BASE.xmax = 0.99; BASE.data = EEG.data(1, 1:100);
stim = struct('type', 'stim', 'latency', 500, 'duration', 0);
bound = struct('type', 'boundary', 'latency', 50.5, 'duration', 5);

% continuous data: every removal that can leave no event
OOB = BASE; OOB.event = stim; OOB.urevent = stim; OOB.event.urevent = 1;
NANLAT = BASE; NANLAT.event = stim; NANLAT.event.latency = NaN;
FIRST = BASE; FIRST.event = bound; FIRST.event.latency = 0.5; FIRST.event.duration = 0;
LAST = BASE; LAST.event = bound; LAST.event.latency = 101;
sets = {OOB, NANLAT, FIRST, LAST};
for i = 1:length(sets)
  OUT = eeg_checkset(sets{i}, 'eventconsistency');
  assert(isempty(OUT.event));
  assert(isequal(OUT.urevent, sets{i}.urevent));
end

% a valid boundary stays, also when the data are not in memory
datas = {BASE.data, 'x.fdt', []};
for i = 1:length(datas)
  KEEP = BASE; KEEP.data = datas{i}; KEEP.event = bound;
  OUT = eeg_checkset(KEEP, 'eventconsistency');
  assert(length(OUT.event) == 1 && OUT.event.latency == 50.5);
  KEEP.event = [stim bound]; KEEP.event(1).latency = 10;
  OUT = eeg_checkset(KEEP, 'eventconsistency');
  assert(isequal([OUT.event.latency], [10 50.5]));
end
DUP = BASE; DUP.event = [bound bound];
OUT = eeg_checkset(DUP, 'eventconsistency');
assert(length(OUT.event) == 1 && OUT.event.duration == 10);

% epoched data: no event left, user epoch fields stay
EP = BASE; EP.trials = 3; EP.data = EEGep.data(1, 1:100, 1:3);
EP.event = struct('type', {'a', 'b', 'c'}, 'latency', {10, 110, 210}, 'epoch', {1, 2, 3});
EP = eeg_checkset(EP, 'eventconsistency');
[EP.epoch.cond] = deal('u');
BADEP = EP; [BADEP.event.epoch] = deal(9);
BADLAT = EP; [BADLAT.event.latency] = deal(9999);
sets = {BADEP, BADLAT};
for i = 1:length(sets)
  OUT = eeg_checkset(sets{i}, 'eventconsistency');
  assert(isempty(OUT.event));
  assert(length(OUT.epoch) == 3 && isequal(fieldnames(OUT.epoch), {'cond'}));
end
BADSIZE = BADLAT; BADSIZE.epoch = BADSIZE.epoch(1:2);
OUT = eeg_checkset(BADSIZE, 'eventconsistency');
assert(isempty(OUT.event) && isempty(OUT.epoch));

% the next datasets of an array are still checked
ONE = eeg_checkset(OOB);
TWO = BASE; TWO.event = [stim stim]; TWO.event(1).latency = 10;
OUT = eeg_checkset([ONE eeg_checkset(TWO)], 'eventconsistency');
assert(isempty(OUT(1).event) && length(OUT(2).event) == 1);
