EEGep.data = single(EEGep.data);
EEGep.specdata = [];
EEGspec = pop_rejspec(EEGep, 1, 'elecrange', 1:EEGep.nbchan, 'method', 'fft', 'threshold', [-30 30], 'freqlimits', [15 30], 'eegplotreject', 0);
d = double(EEGep.data);
s = fft(d - repmat(mean(d, 2), [1 size(d, 2) 1]), size(d, 2), 2);
s = 10*log10(abs(s(:, 2:size(d, 2)/2+1, :)).^2);
s = s - repmat(mean(s, 3), [1 1 size(d, 3)]);
assert(isa(EEGspec.specdata, 'double') && max(abs(EEGspec.specdata(:) - s(:))) < 1e-6);
