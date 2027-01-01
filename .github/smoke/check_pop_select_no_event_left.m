% Cropping away every event must leave no marker from the original epochs (1477).
E = eeg_emptyset;
E.srate = 100;
E.xmin = -0.5;
E.xmax = 0.77;
E.nbchan = 1;
E.trials = 3;
E.pnts = 128;
E.data = repmat(1:128, [1 1 3]);
E.event = struct('type', 'pulse', 'epoch', {1 2 3}, 'latency', {22 150 278});
E = eeg_checkset(E, 'eventconsistency');
E = eeg_checkset(E, 'makeur');

for crop = {{'time', [0.2 0.6], 40}, {'point', [71 111], 40}, {'notime', [-0.5 0.2], 57}}
  args = crop{1};
  Y = pop_select(E, args{1}, args{2});
  assert(isempty(Y.event) && Y.trials == 3 && Y.pnts == args{3});
  assert(numel(Y.epoch) == 3 && isempty(fieldnames(Y.epoch)));
  assert(numel(Y.urevent) == 3 && isequaln(Y.urevent, E.urevent));
end
for trials = {2, [2 3]}
  Y = pop_select(E, 'time', [0.2 0.6], 'trial', trials{1});
  assert(isempty(Y.event) && Y.trials == numel(trials{1}));
end

[E.epoch.cond] = deal(1, 2, 3);
Y = pop_select(E, 'time', [0.2 0.6]);
assert(isequal(fieldnames(Y.epoch), {'cond'}) && isequal([Y.epoch.cond], [1 2 3]));

Y = pop_select(E, 'time', [-0.4 0.6]);
assert(isequal([Y.event.latency], [12 112 212]));

% Only the second and third trials contribute events.
E.event(2).latency = 203;
E.event(3).latency = 336;
E = eeg_checkset(E, 'eventconsistency');
Y = pop_select(E, 'time', [0.2 0.6]);
assert(isequal([Y.event.latency], [45 90]) && isequal([Y.event.epoch], [2 3]));
