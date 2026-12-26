% pop_rmbase: a range on continuous data with boundary events corrects the samples it names

BND = EEG;
BND.event(end+1) = BND.event(1);
BND.event(end).type = 'boundary';
BND.event(end).latency = 2000.5;
BND = eeg_checkset(BND, 'eventconsistency');
tol = 1e-4; % data are single precision, in microvolts

% 5 to 20 s is points 641 to 2561, cut by the boundary after point 2000
pieces = {641:2000, 2001:2561};
ref = BND.data;
for iPiece = 1:length(pieces)
  pts = pieces{iPiece};
  ref(:, pts) = BND.data(:, pts) - repmat(mean(double(BND.data(:, pts)), 2), 1, length(pts));
end
OUT = pop_rmbase(BND, [5000 20000]);
assert(isequal(find(BND.times >= 5000 & BND.times <= 20000), 641:2561));
assert(isequal(OUT.data(:, [1:640 2562:end]), BND.data(:, [1:640 2562:end])));
assert(max(max(abs(OUT.data - ref))) < tol);
assert(all(any(OUT.data(:, 641:2561) ~= BND.data(:, 641:2561), 2)));

% the same points given as a point range, and on two channels only
OUTpts = pop_rmbase(BND, [], 641:2561);
assert(isequal(OUTpts.data, OUT.data));
OUTchan = pop_rmbase(BND, [], 641:2561, [2 5]);
assert(isequal(OUTchan.data([2 5], :), OUT.data([2 5], :)));
assert(isequal(OUTchan.data([1 3 4 6:end], :), BND.data([1 3 4 6:end], :)));

% a boundary outside the range does not cut it
ref = BND.data;
ref(:, 641:1000) = BND.data(:, 641:1000) - repmat(mean(double(BND.data(:, 641:1000)), 2), 1, 360);
OUT = pop_rmbase(BND, [], 641:1000);
assert(isequal(OUT.data(:, [1:640 1001:end]), BND.data(:, [1:640 1001:end])));
assert(max(max(abs(OUT.data - ref))) < tol);

% a boundary before the last point of the range leaves that point alone, so it is set to 0
OUT = pop_rmbase(BND, [], 641:2001);
ref = BND.data;
ref(:, 641:2000) = BND.data(:, 641:2000) - repmat(mean(double(BND.data(:, 641:2000)), 2), 1, 1360);
ref(:, 2001) = 0;
assert(max(max(abs(OUT.data - ref))) < tol);

% clipping a range at either end must count the endpoint only once
OUT = pop_rmbase(BND, [], 0:10);
OUTin = pop_rmbase(BND, [], 1:10);
assert(isequal(OUT.data, OUTin.data));
OUT = pop_rmbase(BND, [], BND.pnts-10:BND.pnts+1);
OUTin = pop_rmbase(BND, [], BND.pnts-10:BND.pnts);
assert(isequal(OUT.data, OUTin.data));

% without a range, each continuous region loses its own mean, as before
pieces = {1:2000, 2001:BND.pnts};
ref = BND.data;
for iPiece = 1:length(pieces)
  pts = pieces{iPiece};
  ref(:, pts) = BND.data(:, pts) - repmat(mean(double(BND.data(:, pts)), 2), 1, length(pts));
end
OUT = pop_rmbase(BND, []);
assert(max(max(abs(OUT.data - ref))) < tol);

% without a boundary, the mean of the range is removed from the whole recording, as before
OUT = pop_rmbase(EEG, [5000 20000]);
ref = EEG.data - repmat(mean(double(EEG.data(:, 641:2561)), 2), 1, EEG.pnts);
assert(max(max(abs(OUT.data - ref))) < tol);
