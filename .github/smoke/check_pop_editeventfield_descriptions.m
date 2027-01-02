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

EEGa = eeg_emptyset;
EEGa.nbchan = 1; EEGa.pnts = 100; EEGa.trials = 1; EEGa.srate = 100;
EEGa.xmin = 0; EEGa.xmax = 0.99; EEGa.data = zeros(1, 100, 'single');
EEGa.event = struct('type', 'a', 'latency', 10, 'resp', 3, 'resp_time', 4);
EEGa.eventdescription = {'d_type' 'd_latency' 'd_resp' 'd_resp_time'};
EEGa = eeg_checkset(EEGa);

EEGb = EEGa;
EEGb.event = rmfield(EEGb.event, 'resp');
EEGb.eventdescription(3) = [];

EEGo = pop_editeventfield(EEGa, 'resp', []);
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp_time'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'd_latency' 'd_resp_time'}));

EEGo = pop_editeventfield(EEGa, 'respinfo', 'new');
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp' 'resp_time'}));
assert(isequal(EEGo.eventdescription, {'d_type' 'd_latency' 'new' 'd_resp_time'}));

EEGo = pop_editeventfield(EEGb, 'resp', []);
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp_time'}));
assert(isequal(EEGo.eventdescription, EEGb.eventdescription));

EEGo = pop_editeventfield(EEGb, 'respinfo', 'new');
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp_time'}));
assert(isequal(EEGo.eventdescription, EEGb.eventdescription));

EEGo = pop_editeventfield(EEGb, 'rename', 'resp->answer');
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp_time'}));
assert(isequal(EEGo.eventdescription, EEGb.eventdescription));

EEGo = pop_editeventfield(EEGa, 'rename', 'resp->answer');
assert(isequal(fieldnames(EEGo.event)', {'type' 'latency' 'resp_time' 'answer'}));
assert(isequal(EEGo.eventdescription, EEGa.eventdescription));
