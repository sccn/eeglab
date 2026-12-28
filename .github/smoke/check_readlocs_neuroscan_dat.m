locDir = 'functions/supportfiles/channel_location_files/';
e72 = readlocs('sample_data/scanned72.dat');
assert(length(e72) == 72 && isequal({e72([1:4 72]).labels}, {'Nasion', 'Left', 'Right', 'F7', 'REF'}));
assert(max(abs([e72(4).X e72(4).Y e72(4).Z] - [6.367048 6.037982 4.319882])) < 1e-6);

eGal = readlocs([locDir 'others/galvaniNSL.DAT']);
assert(length(eGal) == 133 && isequal({eGal(1:4).labels}, {'Nasion', 'Left', 'Right', '1'}));

datFiles  = {'neuroscan/NuAmps40.DAT', 'neuroscan/cap128.dat', 'neuroscan/quik128.DAT', 'neuroscan/xyz129.dat'};
datCounts = [45 120 115 129];
datFirst  = {'Nasion', 'FP1', '6', '1'};
for iDat = 1:length(datFiles)
  eDat = readlocs([locDir datFiles{iDat}]);
  assert(length(eDat) == datCounts(iDat) && strcmp(eDat(1).labels, datFirst{iDat}), datFiles{iDat});
end

gateErr = false;
try
  readneurolocs('sample_data/scanned72.dat', 1);
catch
  gateErr = true;
end
assert(gateErr);
