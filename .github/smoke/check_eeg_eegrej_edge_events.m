baseLats = [1 53 100 200 289 500];
cases = { ...
  baseLats, [], [53.25 288.75], {'e1', 'boundary', 'e500'}, [1 52.5 263], 237, 763; ...
  baseLats, [], [53 289], {'e1', 'boundary', 'e500'}, [1 52.5 263], 237, 763; ...
  baseLats, [], [0.5 100.5], {'boundary', 'e200', 'e289', 'e500'}, [0.5 99 188 399], 101, 899; ...
  baseLats, [], [1 100], {'boundary', 'e200', 'e289', 'e500'}, [0.5 100 189 400], 100, 900; ...
  baseLats, [150.5 40], [53.25 288.75], {'e1', 'boundary', 'e500'}, [1 52.5 263], 277, 763; ...
  [1 940 950 951 999 1000], [], [950.5 1000.5], {'e1', 'e940', 'e950', 'boundary'}, [1 940 950 950.5], 50, 950; ...
  [1 52.8 53 100 289 289.2 500], [], [52.75 289.25], {'e1', 'boundary', 'e500'}, [1 52.5 263], 237, 763 ...
};

for iCase = 1:size(cases, 1)
  evLats = cases{iCase, 1};
  extraBound = cases{iCase, 2};
  region = cases{iCase, 3};
  expTypes = cases{iCase, 4};
  expLats = cases{iCase, 5};
  expBoundDur = cases{iCase, 6};
  expPnts = cases{iCase, 7};

  IN = eeg_emptyset();
  IN.data = reshape(1:2000, 2, 1000);
  IN.srate = 100;
  IN.nbchan = 2;
  IN.pnts = 1000;
  IN.trials = 1;
  IN.xmin = 0;
  IN.xmax = 9.99;
  IN.event = struct('type', {}, 'latency', {}, 'duration', {});
  for iEv = 1:length(evLats)
    IN.event(end+1) = struct('type', ['e' num2str(evLats(iEv))], 'latency', evLats(iEv), 'duration', 0);
  end
  if ~isempty(extraBound)
    IN.event(end+1) = struct('type', 'boundary', 'latency', extraBound(1), 'duration', extraBound(2));
  end
  IN = eeg_checkset(IN, 'eventconsistency');

  lastwarn('');
  OUT = eeg_eegrej(IN, region);
  assert(isempty(strfind(lastwarn, 'legacy method')));
  assert(isequal({OUT.event.type}, expTypes));
  assert(isequal([OUT.event.latency], expLats));
  boundMask = strcmp({OUT.event.type}, 'boundary');
  assert(isequal([OUT.event(boundMask).duration], expBoundDur));
  assert(isequal(OUT.pnts, expPnts));
  if iCase == 1
    assert(isequal(OUT.data, IN.data(:, [1:52 290:1000])));
  end
end
