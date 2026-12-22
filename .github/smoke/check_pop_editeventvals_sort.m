refEpoch = [EEGep.event.epoch];
refLat = [EEGep.event.latency];
EEGrev = EEGep;
EEGrev.event = EEGrev.event(end:-1:1);
EEGrev = eeg_checkset(EEGrev, 'eventconsistency');
assert(isequal([EEGrev.event.epoch], refEpoch) && isequal([EEGrev.event.latency], refLat));
EEGrev2 = eeg_checkset(EEGrev, 'eventconsistency');
assert(isequal(EEGrev2.event, EEGrev.event));
EEGs = EEGep;
EEGs.event = EEGs.event(1:4);
tmpep = [2 2 1 1];
tmplat = [200 100 200 100];
for iEv = 1:4
  EEGs.event(iEv).epoch = tmpep(iEv);
  EEGs.event(iEv).latency = tmplat(iEv);
end
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 0 'latency' 0});
assert(isequal([EEGo.event.epoch], [1 1 2 2]) && isequal([EEGo.event.latency], [100 200 100 200]));
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 0 'latency' 1});
assert(isequal([EEGo.event.epoch], [1 1 2 2]) && isequal([EEGo.event.latency], [200 100 200 100]));
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 1 'latency' 0});
assert(isequal([EEGo.event.epoch], [2 2 1 1]) && isequal([EEGo.event.latency], [100 200 100 200]));
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 1 'latency' 1});
assert(isequal([EEGo.event.epoch], [2 2 1 1]) && isequal([EEGo.event.latency], [200 100 200 100]));
EEGo = pop_editeventvals(EEGs, 'sort', {'latency' 1});
assert(isequal([EEGo.event.latency], [200 200 100 100]));
