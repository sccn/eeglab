% 'percent' on one epoch uses the first part of the data (sccn/eeglab#1119)
data = double(EEG.data(1:4,:));
half = round(size(data,2)*0.5);
spec50   = spectopo(data, 0, EEG.srate, 'plot', 'off', 'verbose', 'off', 'percent', 50);
specHalf = spectopo(data(:,1:half), 0, EEG.srate, 'plot', 'off', 'verbose', 'off');
specAll  = spectopo(data, 0, EEG.srate, 'plot', 'off', 'verbose', 'off');
spec100  = spectopo(data, 0, EEG.srate, 'plot', 'off', 'verbose', 'off', 'percent', 100);
assert(isequal(spec50, specHalf));
assert(isequal(specAll, spec100));
assert(~isequal(spec50, specAll));
