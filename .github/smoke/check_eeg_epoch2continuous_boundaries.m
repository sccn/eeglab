% A join lies halfway between the last sample of one epoch and the next sample.
E3 = eeg_emptyset;
E3.srate = 100;
E3.xmin = 0;
E3.data = reshape(1:60, 2, 10, 3);
E3.nbchan = 2;
E3.pnts = 10;
E3.trials = 3;
E3 = eeg_checkset(E3);
C = eeg_epoch2continuous(E3);
assert(C.trials == 1 && C.pnts == 30);
assert(isequal([C.event.latency], [10.5 20.5]));

% Joining the same samples with pop_mergeset gives the same breaks.
for k = 1:3
  P = eeg_emptyset;
  P.srate = E3.srate;
  P.xmin = 0;
  P.data = E3.data(:, :, k);
  P.nbchan = E3.nbchan;
  P.pnts = E3.pnts;
  P.trials = 1;
  P = eeg_checkset(P);
  if k == 1
    M = P;
  else
    M = pop_mergeset(M, P);
  end
end
assert(isequal([C.event.latency], [M.event.latency]));
assert(isequal(double(C.data), double(M.data)));

% In the std_spec path, keep samples 6 to 10 and reject 11 to 15 across the join.
E4 = eeg_emptyset;
E4.srate = 100;
E4.xmin = 0;
E4.data = reshape(repmat(1:44, 2, 1), 2, 11, 4);
E4.nbchan = 2;
E4.pnts = 11;
E4.trials = 4;
E4 = eeg_checkset(E4);
R = eeg_regepochs(eeg_epoch2continuous(E4), 0.05, [0 0.05]);
assert(isequal(squeeze(R.data(1, 1, :))', [1 6 16 26 36]));

% Recorded epochs keep their samples and original event latencies.
EP = pop_select(EEGep, 'trial', 1:3);
CE = eeg_epoch2continuous(EP);
bnd = eeg_findboundaries(CE.event);
assert(isequal(sort([CE.event(bnd).latency]), (1:2)*EP.pnts+0.5));
other = setdiff(1:length(CE.event), bnd);
assert(isequal([CE.event(other).latency], [EP.event.latency]));
assert(isequal(CE.data, reshape(EP.data, EP.nbchan, [])));
