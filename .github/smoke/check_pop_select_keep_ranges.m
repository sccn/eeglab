% Each value identifies its original sample, starting at zero.
in = eeg_emptyset();
in.data = double(0:9);
in.nbchan = 1;
in.pnts = 10;
in.trials = 1;
in.srate = 100;
in.xmax = 0.09;
in = eeg_checkset(in);

% Keep adjacent intervals separate, even when supplied in reverse order.
ranges = {[6 9; 1 3], [4 8; 1 3], [1 3; 4 8], [2 4; 4 9], ...
          [4 9; 2 6], [6 8; 2 4; 4 6], [1 10; 3 5], [3 5; 1 10], ...
          [2 9; 4 6], [2 5; 2 5]};
expected = {[0 1 2 5 6 7 8], [0 1 4 5 6 7], [0 1 4 5 6 7], 1:8, ...
            1:8, 1:7, 0:9, 0:9, 1:8, 1:4};
for k = 1:numel(ranges)
  points = pop_select(in, 'point', ranges{k});
  seconds = pop_select(in, 'time', (ranges{k} - 1) / in.srate);
  assert(isequal(points.data, expected{k}));
  assert(isequal(seconds.data, expected{k}));
  assert(isequaln(points.event, seconds.event));
  if k == 1
    assert(all(strcmp({points.event.type}, 'boundary')));
    assert(isequal([[points.event.latency]' [points.event.duration]'], [3.5 2; 7.5 1]));
  end
end

% Compare entire datasets on the sample recording, including event timing.
assert(isequaln(pop_select(EEG, 'point', [300 400; 100 200]), pop_select(EEG, 'point', [100 200; 300 400])));
assert(isequaln(pop_select(EEG, 'point', [100 300; 200 400]), pop_select(EEG, 'point', [100 400])));
assert(isequaln(pop_select(EEG, 'time', [3 4; 1 2]), pop_select(EEG, 'time', [1 2; 3 4])));
assert(isequaln(pop_select(EEG, 'time', [1 3; 2 4]), pop_select(EEG, 'time', [1 4])));
out = pop_select(EEG, 'point', [276 525]);
assert(out.pnts == 250);
b = out.event(strcmp({out.event.type}, 'boundary'));
assert(isequal([[b.latency]' [b.duration]'], [0.5 275; 250.5 29979]));
