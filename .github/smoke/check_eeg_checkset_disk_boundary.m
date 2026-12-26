% The last boundary of data still on disk is kept unless it is after the end of the data.
IN = eeg_emptyset();
IN.data = zeros(2, 1000);
IN.srate = 100;
IN.nbchan = 2;
IN.pnts = 1000;
IN.trials = 1;
IN.xmin = 0;
IN.xmax = 9.99;
IN.event = struct('type', {'e1' 'boundary' 'boundary'}, 'latency', {10 300.5 1000.5}, 'duration', {0 5 7});
names = {'in set file' 'a_long_file_name_for_the_data.fdt'};
for iName = 1:length(names)
  DISK = IN;
  DISK.data = names{iName};
  MEM = eeg_checkset(IN, 'eventconsistency');
  OUT = eeg_checkset(DISK, 'eventconsistency');
  assert(length(MEM.event) == 3);
  assert(isequal(MEM.event, OUT.event));
  assert(ischar(OUT.data));

  AFTER = IN;
  AFTER.event(3).latency = 1001;
  DISK = AFTER;
  DISK.data = names{iName};
  MEM = eeg_checkset(AFTER, 'eventconsistency');
  OUT = eeg_checkset(DISK, 'eventconsistency');
  assert(length(MEM.event) == 2);
  assert(isequal(MEM.event, OUT.event));
end
