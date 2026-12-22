dataS = single(EEG.data(1:4,:));
bnd = [0 10000 20000 EEG.pnts];
specS = spectopo(dataS, EEG.pnts, EEG.srate, 'plot', 'off', 'verbose', 'off', 'boundaries', bnd);
specD = spectopo(double(dataS), EEG.pnts, EEG.srate, 'plot', 'off', 'verbose', 'off', 'boundaries', bnd);
assert(isa(specS, 'double') && isequal(specS, specD));
