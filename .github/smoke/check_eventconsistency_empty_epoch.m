% Empty epochs stay in the event list without taking a trial's event index.
BASE = eeg_emptyset();
BASE.nbchan = 1; BASE.pnts = 100; BASE.srate = 100;
BASE.xmin = 0; BASE.xmax = 0.99;
types = {'s1', 's2', 's3', 's4', 's5'};
% trials, epochs, latencies, expected event order
cases = {
  1, {[]},            {10},                   1
  1, {[], 2},         {10, 20},               1
  1, {1, [], 2},      {10, 20, 30},           [2 1]
  3, {1, [], 2, 3, 9}, {10, 20, 130, 240, 50}, [2 1 3 4]
  3, {1, '', 2, 3},   {10, 20, 130, 240},     [2 1 3 4]
  1, {1, 2},          {10, 20},               1
  1, {NaN, 1},        {10, 20},               [2 1]
  1, {'1', '1'},      {10, 20},               []
  3, {3, 1, 2},       {240, 10, 130},         [2 3 1]
};
for i = 1:size(cases, 1)
  BASE.trials = cases{i, 1};
  BASE.data = EEGep.data(1, 1:100, 1:BASE.trials);
  epochs = cases{i, 2};
  BASE.event = struct('type', types(1:length(epochs)), 'latency', cases{i, 3}, 'epoch', epochs);
  OUT = eeg_checkset(BASE, 'eventconsistency');
  order = cases{i, 4};
  if isempty(order)
    assert(isempty(OUT.event));
  else
    assert(isequal({OUT.event.type}, types(order)));
  end
  if BASE.trials > 1 && any(cellfun(@isempty, epochs))
    assert(isequal({OUT.event.epoch}, {[], 1, 2, 3}));
    assert(isequal({OUT.epoch.event}, {2, 3, 4}));
    assert(isequal([OUT.epoch.eventlatency], [90 290 390]));
    AGAIN = eeg_checkset(OUT, 'eventconsistency');
    assert(isequal(AGAIN.event, OUT.event));
    assert(isequal(AGAIN.epoch, OUT.epoch));
  elseif BASE.trials > 1
    assert(isequaln({OUT.event.epoch}, epochs(order)));
  end
end
