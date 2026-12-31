EEGd = eeg_emptyset;
EEGd.nbchan = 1; EEGd.pnts = 100; EEGd.trials = 2; EEGd.srate = 100;
EEGd.xmin = 0; EEGd.xmax = 0.99; EEGd.data = zeros(1, 100, 2, 'single');
EEGd.event = struct('type', 'a', 'latency', 10, 'epoch', 1, 'cond', 3);
EEGd.eventdescription = {'d_type' 'd_latency' 'd_epoch' 'd_cond'};
EEGd = eeg_checkset(EEGd);

EEGo = pop_editeventfield(EEGd, 'cond', []);
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'epoch'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'd_latency' 'd_epoch'}));

EEGo = pop_editeventfield(EEGd, 'condinfo', 'new');
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'epoch' 'cond'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'd_latency' 'd_epoch' 'new'}));

EEGo = pop_editeventfield(EEGd, 'newf', 5);
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'epoch' 'cond' 'newf'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'd_latency' 'd_epoch' 'd_cond' ''}));

EEGo = pop_editeventfield(EEGd, 'indices', 1);
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'epoch' 'cond'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'd_latency' 'd_epoch' 'd_cond'}));

EEGd.trials = 1;
EEGd.data = zeros(1, 100, 'single');
EEGd.event = struct('type', 'a', 'latency', 10, 'urevent', 1, 'cond', 3);
EEGd.urevent = struct('type', 'a', 'latency', 10);
EEGd.eventdescription = {'d_type' 'd_latency' 'd_urevent' 'd_cond'};
EEGd = eeg_checkset(EEGd);
EEGo = pop_editeventfield(EEGd, 'cond', []);
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'urevent'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'd_latency' 'd_urevent'}));
