eAsc = readlocs('functions/supportfiles/channel_location_files/neuroscan/cap128.asc');
assert(isequal(size(eAsc), [1 128]) && length(unique({eAsc.labels})) == 128);
iAsc = [1 2 3 18 55 66 100 121 128];
assert(isequal({eAsc(iAsc).labels}, {'fp1', 'fpz', 'fp3', 'fz', 't3', 't4', 'pz', 'oz', 'o2p'}));
xAsc = [0.402 0.499 0.589 0.503 0.149 0.844 0.505 0.504 0.612] - 0.5;
yAsc = 0.5 - [0.023 0.023 0.023 0.243 0.467 0.465 0.678 0.849 0.948];
assert(max(abs([eAsc(iAsc).theta] - atan2d(xAsc, yAsc))) < 1e-10);
assert(max(abs([eAsc(iAsc).radius] - sqrt(xAsc.^2 + yAsc.^2))) < 1e-10);
% nose along +X and left ear along +Y: fp1 is front left, oz is at the back, t3 left, t4 right
assert(eAsc(1).X > 0 && eAsc(1).Y > 0 && eAsc(121).X < 0 && eAsc(55).Y > 0 && eAsc(66).Y < 0);
