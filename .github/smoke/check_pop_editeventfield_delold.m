EEGd = eeg_emptyset;
EEGd.nbchan = 1; EEGd.pnts = 100; EEGd.trials = 1; EEGd.srate = 100;
EEGd.xmin = 0; EEGd.xmax = 0.99; EEGd.data = zeros(1, 100, 'single');
EEGd.event = struct('type', 'a', 'latency', 10, 'resp', 3, 'resp_time', 4);
EEGd.eventdescription = {'d_type' 'd_latency' 'd_resp' 'd_resp_time'};
EEGd = eeg_checkset(EEGd);

EEGo = pop_editeventfield(EEGd, 'delold', 'yes', 'latency', [0.1 0.2]);
assert(isequal(fieldnames(EEGo.event)', {'latency' 'var1' 'urevent'}));
assert(isequal(EEGo.eventdescription, {'' '' ''}), 'Replacement kept old descriptions.');

EEGo = pop_editeventfield(EEGd, 'delold', 'yes', 'latency', [0.1; 0.2]);
assert(isequal(fieldnames(EEGo.event)', {'latency' 'urevent'}));
assert(isequal(EEGo.eventdescription, {'' ''}));
assert(isequal([EEGo.event.latency], [11 21]));

EEGo = pop_editeventfield(EEGd, 'delold', 'yes', 'latency', [0.1; 0.2], 'latencyinfo', 'new');
assert(isequal(fieldnames(EEGo.event)', {'latency' 'urevent'}));
assert(isequal(EEGo.eventdescription, {'new' ''}));

EEGo = pop_editeventfield(EEGd, 'latencyinfo', 'new', 'delold', 'yes', 'latency', [0.1; 0.2]);
assert(isequal(fieldnames(EEGo.event)', {'latency' 'urevent'}));
assert(isequal(EEGo.eventdescription, {'' ''}));

EEGo = pop_editeventfield(EEGd, 'delold', 'no', 'latency', 0.1);
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp' 'resp_time'}));
assert(isequal(EEGo.eventdescription, EEGd.eventdescription));

EEGo = pop_editeventfield(EEGd, 'delold', 'yes', 'latencyinfo', 'new');
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp' 'resp_time'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'new' 'd_resp' 'd_resp_time'}));
