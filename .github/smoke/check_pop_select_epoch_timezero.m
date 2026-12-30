% Integer time zero must select the same samples in every trial (issue 1107).
for xmin = [-0.29 -0.28 -0.30 -0.57 -0.58 -1.13 -1.14 -1.15 -1.16]
  E = eeg_emptyset;
  E.srate = 100;
  E.xmin = xmin;
  E.xmax = xmin + 1.27;
  E.nbchan = 1;
  E.trials = 3;
  E.pnts = 128;
  pulse = 1 - round(xmin * E.srate);
  E.data = zeros(1, 128, 3);
  E.data(1, pulse, :) = 1;
  E.event = struct('type', 'pulse', 'epoch', {1 2 3}, ...
                   'latency', num2cell(pulse + [0 128 256]));
  E = eeg_checkset(E, 'eventconsistency');
  Y = pop_select(E, 'time', [-0.01 0.07]);
  if xmin == -0.29
    original = E;
    P = pop_select(E, 'point', [29 37]);
    assert(isequaln(P.data, Y.data) && isequaln(P.times, Y.times));
    assert(isequaln(P.event, Y.event));
    assert(P.pnts == 8 && P.trials == 3 && P.xmin == -0.01 && P.xmax == 0.06);
  end
  assert(Y.pnts == 8 && Y.trials == 3 && Y.xmin == -0.01 && Y.xmax == 0.06);
  [~, peaks] = max(Y.data, [], 2);
  assert(isequal(peaks(:)', [2 2 2]));
  assert(isequal([Y.event.latency] - [0 1 2]*Y.pnts, [2 2 2]));
end

E = original;
for Y = {pop_select(E, 'point', [1 37]), pop_select(E, 'time', [-0.29 0.07])}
  B = Y{1};
  assert(B.trials == 3 && B.pnts == 36 && isequal(B.data, E.data(:, 1:36, :)));
end
for Y = {pop_select(E, 'nopoint', [1 28]), pop_select(E, 'notime', [-0.29 -0.02])}
  B = Y{1};
  assert(B.trials == 3 && B.pnts == 100 && isequal(B.data, E.data(:, 28:127, :)));
  assert(isequal([B.event.latency], [3 103 203]));
end

E = eeg_emptyset;
E.nbchan = 1;
E.srate = 100;
E.xmin = -0.29;
E.xmax = 0.02;
E.trials = 2;
E.pnts = 32;
E.data = zeros(1, 32, 2);
E.data(1, 30, :) = 1;
E = eeg_checkset(E);
Y = pop_select(E, 'point', [29 32]);
[~, peaks] = max(Y.data, [], 2);
assert(Y.pnts == 3 && isequal(peaks(:)', [2 2]));

% The ramp identifies the source sample. Fractional event offsets must survive.
for params = [100 -0.29 -1 29; 100 -0.289999 -1 28; 128 -0.1 -10 3; 300 -1/900 0 1]'
  E = eeg_emptyset;
  E.nbchan = 1;
  E.srate = params(1);
  E.xmin = params(2);
  E.xmax = E.xmin + 127/E.srate;
  E.trials = 3;
  E.pnts = 128;
  E.data = repmat(1:128, [1 1 3]);
  if E.srate ~= 100
    E.event = struct('type', 'test', 'epoch', {1 2 3}, 'latency', {5 133 261});
  end
  E = eeg_checkset(E, 'eventconsistency');
  offset = params(3);
  Y = pop_select(E, 'time', [offset offset+8]/E.srate);
  assert(all(Y.data(1, 1, :) == params(4)));
  if E.srate ~= 100
    t0 = 1 - E.xmin*E.srate;
    anchors = linspace(t0, 256+t0, 3);
    expected = [5 133 261] - anchors - offset + 1 + [0 8 16];
    assert(isequal([Y.event.latency], expected));
  end
end

for Y = {pop_select(EEGep, 'point', [65 193]), pop_select(EEGep, 'time', [-0.5 0.5])}
  B = Y{1};
  assert(B.pnts == 128 && B.xmin == -0.5);
  assert(isequal(B.data, EEGep.data(:, 65:192, :)));
end
