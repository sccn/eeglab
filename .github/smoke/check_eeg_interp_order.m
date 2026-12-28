% Reordering a complete channel set in eeg_interp moves data, chanlocs, and channel indices together.
n = EEGep.nbchan;
orders = {
  n:-1:1
  [2:n 1]
  [17:n 1:16]
  [3 1 4 2 8 6 7 5 9:n]
  [2:2:n 1:2:n]
};

for k = 1:length(orders)
  p = orders{k};
  EEGout = eeg_interp(EEGep, EEGep.chanlocs(p), 'spherical');
  assert(isequal(EEGout.data, EEGep.data(p, :, :)));
  assert(isequal({EEGout.chanlocs.labels}, {EEGep.chanlocs(p).labels}));
  assert(isequal([EEGout.chanlocs.X], [EEGep.chanlocs(p).X]));
  assert(isequal([EEGout.chanlocs.Y], [EEGep.chanlocs(p).Y]));
  assert(isequal([EEGout.chanlocs.Z], [EEGep.chanlocs(p).Z]));
end

req = EEGep.chanlocs(orders{1});
req(1).X = req(1).X + 10;
EEGkeep = eeg_interp(EEGep, req, 'spherical');
assert(isequal([EEGkeep.chanlocs.X], [EEGep.chanlocs(orders{1}).X]));

EEGsub = EEGep;
EEGsub.icachansind = [25 4 19 8 12 31];
EEGsub.chaninfo.icachansind = EEGsub.icachansind;
m = length(EEGsub.icachansind);
EEGsub.icasphere = EEGep.icasphere(1:m, 1:m);
EEGsub.icaweights = EEGep.icaweights(1:m, 1:m);
EEGsub.icawinv = EEGep.icawinv(1:m, 1:m);
EEGsub.icaact = [];
EEGsub.dipfit.chansel = [31; 8; 19; 4];

refIcaData = EEGsub.data(EEGsub.icachansind, :, :);
refIcaLabels = {EEGsub.chanlocs(EEGsub.icachansind).labels};
refDipData = EEGsub.data(EEGsub.dipfit.chansel, :, :);
refDipLabels = {EEGsub.chanlocs(EEGsub.dipfit.chansel).labels};

for k = 1:length(orders)
  p = orders{k};
  EEGout = eeg_interp(EEGsub, EEGsub.chanlocs(p), 'spherical');
  assert(isequal(size(EEGout.icachansind), size(EEGsub.icachansind)));
  assert(isequal(EEGout.chaninfo.icachansind, EEGout.icachansind));
  assert(isequal(EEGout.data(EEGout.icachansind, :, :), refIcaData));
  assert(isequal({EEGout.chanlocs(EEGout.icachansind).labels}, refIcaLabels));
  assert(isequal(EEGout.icaweights, EEGsub.icaweights));
  assert(isequal(EEGout.icasphere, EEGsub.icasphere));
  assert(isequal(EEGout.icawinv, EEGsub.icawinv));
  assert(isequal(size(EEGout.dipfit.chansel), size(EEGsub.dipfit.chansel)));
  assert(isequal(EEGout.data(EEGout.dipfit.chansel, :, :), refDipData));
  assert(isequal({EEGout.chanlocs(EEGout.dipfit.chansel).labels}, refDipLabels));
end

EEGsame = eeg_interp(EEGsub, EEGsub.chanlocs, 'spherical');
assert(isequal(EEGsame.data, EEGsub.data));
assert(isequal({EEGsame.chanlocs.labels}, {EEGsub.chanlocs.labels}));
assert(isequal(EEGsame.icachansind, EEGsub.icachansind));
assert(isequal(EEGsame.chaninfo.icachansind, EEGsub.chaninfo.icachansind));
assert(isequal(EEGsame.dipfit.chansel, EEGsub.dipfit.chansel));

EEGpart = eeg_interp(EEGsub, EEGep.chanlocs([5 2]), 'spherical');
assert(isequal(EEGpart.data, EEGsub.data));
assert(isequal({EEGpart.chanlocs.labels}, {EEGsub.chanlocs.labels}));
assert(isequal(EEGpart.icachansind, EEGsub.icachansind));
assert(isequal(EEGpart.chaninfo.icachansind, EEGsub.chaninfo.icachansind));
assert(isequal(EEGpart.dipfit.chansel, EEGsub.dipfit.chansel));

EEGdup = EEGsub;
EEGdup.chanlocs(2).labels = EEGdup.chanlocs(1).labels;
EEGdupOut = eeg_interp(EEGdup, EEGep.chanlocs, 'spherical');
assert(isequal(EEGdupOut.data, EEGdup.data));
assert(isequal({EEGdupOut.chanlocs.labels}, {EEGdup.chanlocs.labels}));
assert(isequal(EEGdupOut.icachansind, EEGdup.icachansind));

EEGrm1 = pop_select(EEGep, 'nochannel', 10);
q = EEGrm1.nbchan:-1:1;
EEGrm2 = EEGrm1;
EEGrm2.data = EEGrm1.data(q, :, :);
EEGrm2.chanlocs = EEGrm1.chanlocs(q);
EEGint1 = eeg_interp(EEGrm1, EEGep.chanlocs, 'spherical');
EEGint2 = eeg_interp(EEGrm2, EEGep.chanlocs, 'spherical');
assert(isequal({EEGint1.chanlocs.labels}, {EEGep.chanlocs.labels}));
assert(isequal({EEGint2.chanlocs.labels}, {EEGep.chanlocs.labels}));
scale = max(abs(double(EEGint1.data(:))));
assert(scale > 0);
assert(max(abs(double(EEGint1.data(:)) - double(EEGint2.data(:)))) <= 1e-5 * scale);

EEG6 = pop_select(EEGep, 'channel', 1:6, 'trial', 1:2);
EEG6.icachansind = [5 2 6];
EEG6.chaninfo.icachansind = EEG6.icachansind;
EEG6.icasphere = EEGep.icasphere(1:3, 1:3);
EEG6.icaweights = EEGep.icaweights(1:3, 1:3);
EEG6.icawinv = EEGep.icawinv(1:3, 1:3);
EEG6.icaact = [];
EEG6.dipfit = struct('chansel', [6; 2]);
ref6IcaData = EEG6.data(EEG6.icachansind, :, :);
ref6IcaLabels = {EEG6.chanlocs(EEG6.icachansind).labels};
ref6DipData = EEG6.data(EEG6.dipfit.chansel, :, :);
allOrders6 = perms(1:6);
for k = 1:size(allOrders6, 1)
  p = allOrders6(k, :);
  EEGout6 = eeg_interp(EEG6, EEG6.chanlocs(p), 'spherical');
  assert(isequal(EEGout6.data, EEG6.data(p, :, :)));
  assert(isequal({EEGout6.chanlocs.labels}, {EEG6.chanlocs(p).labels}));
  assert(isequal(EEGout6.data(EEGout6.icachansind, :, :), ref6IcaData));
  assert(isequal({EEGout6.chanlocs(EEGout6.icachansind).labels}, ref6IcaLabels));
  assert(isequal(EEGout6.data(EEGout6.dipfit.chansel, :, :), ref6DipData));
end

% Restoring a missing channel must keep DIPFIT on the same recorded electrodes.
EEGnoica = EEGrm1;
EEGnoica.icasphere = [];
EEGnoica.icaweights = [];
EEGnoica.icawinv = [];
EEGnoica.icachansind = [];
EEGnoica.icaact = [];
cases = {
  EEGrm1,   [30 8 18 4],    EEGep.chanlocs,           [31 8 19 4]
  EEGrm1,   [30; 8; 18; 4], EEGep.chanlocs,           [31; 8; 19; 4]
  EEGrm2,   [2 24 14 28],   EEGep.chanlocs,           [31 8 19 4]
  EEGrm1,   [30 8 18 4],    EEGep.chanlocs(32:-1:1), [2 25 14 29]
  EEGrm1,   [30 8 18 4],    EEGep.chanlocs(10),       [30 8 18 4]
  EEGnoica, [30 8 18 4],    EEGep.chanlocs,           [31 8 19 4]
  EEGrm1,   [],             EEGep.chanlocs,           []
  EEGrm1,   1:32,           EEGep.chanlocs,           1:32
};
for k = 1:size(cases, 1)
  EEGin = cases{k, 1};
  sel = cases{k, 2};
  EEGin.dipfit = struct('chansel', sel);
  EEGout = eeg_interp(EEGin, cases{k, 3}, 'spherical');
  outsel = EEGout.dipfit.chansel;
  assert(isequal(outsel, cases{k, 4}));
  if ~isempty(sel) && all(sel <= EEGin.nbchan)
    assert(isequal({EEGout.chanlocs(outsel).labels}, {EEGin.chanlocs(sel).labels}));
    assert(isequal(EEGout.data(outsel, :, :), EEGin.data(sel, :, :)));
  end
end
