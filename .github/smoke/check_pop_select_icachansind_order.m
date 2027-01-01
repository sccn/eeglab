% pop_select keeps each column of the ICA weights on its own channel when icachansind is not ascending.
n = EEGep.nbchan;
act = @(X) (X.icaweights * X.icasphere) * double(X.data(X.icachansind, :, 1));
ref = act(EEGep);
refLabels = {EEGep.chanlocs(EEGep.icachansind).labels};
orders = {n:-1:1, [3 1 4 2 8 6 7 5 9:n], [2:2:n 1:2:n]};
rmsets = {[3 10], [1 2], [n-1 n], 5, [2 17 30]};

for k = 1:length(orders)
  R = eeg_interp(EEGep, EEGep.chanlocs(orders{k}), 'spherical');
  assert(any(diff(R.icachansind) < 0));

  % Selecting trials moves nothing in the ICA fields.
  S = pop_select(R, 'trial', 1:2);
  assert(isequal(S.icachansind, R.icachansind));
  assert(isequal(S.icaweights, R.icaweights));
  assert(isequal(S.icasphere, R.icasphere));
  assert(isequal(S.icawinv, R.icawinv));
  assert(isequal({S.chanlocs(S.icachansind).labels}, refLabels));
  a = act(S);
  for c = 1:size(a, 1)
    r = corrcoef(ref(c, :), a(c, :));
    assert(r(1, 2) > 1 - 1e-10);
  end

  % Removing channels gives the same ICA fields as from the dataset in ascending order.
  for m = 1:length(rmsets)
    labs = {EEGep.chanlocs(rmsets{m}).labels};
    SE = pop_select(EEGep, 'nochannel', labs);
    SR = pop_select(R, 'nochannel', labs);
    assert(isequal({SR.chanlocs(SR.icachansind).labels}, {SE.chanlocs(SE.icachansind).labels}));
    assert(isequal(SR.icawinv, SE.icawinv));
    scale = max(abs(SE.icaweights(:)));
    assert(max(abs(SR.icaweights(:) - SE.icaweights(:))) <= 1e-10 * scale);
    assert(isequal(SR.icasphere, SE.icasphere));
    aE = act(SE);
    aR = act(SR);
    assert(max(abs(aR(:) - aE(:))) <= 1e-8 * max(abs(aE(:))));
  end
end

% ICA on a subset of the channels, in mixed order, with channels removed inside and outside the list.
EEGsub = EEGep;
EEGsub.icachansind = [25 4 19 8 12 31];
EEGsub.chaninfo.icachansind = EEGsub.icachansind;
m = length(EEGsub.icachansind);
EEGsub.icasphere = EEGep.icasphere(1:m, 1:m);
EEGsub.icaweights = EEGep.icaweights(1:m, 1:m);
EEGsub.icawinv = EEGep.icawinv(1:m, 1:m);
EEGsub.icaact = [];
out = pop_select(EEGsub, 'nochannel', [1 8 25]);
assert(isequal(out.icachansind, [3 17 10 28]));
% eeg_checkset can rescale components. Compare with the same removal in ascending order.
ascending = EEGsub;
[ascending.icachansind, order] = sort(EEGsub.icachansind);
ascending.chaninfo.icachansind = ascending.icachansind;
ascending.icawinv = EEGsub.icawinv(order, :);
ascending.icasphere = EEGsub.icasphere(:, order);
expected = pop_select(ascending, 'nochannel', [1 8 25]);
refInv = expected.icawinv([1 3 2 4], :); % [4 12 19 31] in the order [4 19 12 31]
assert(max(abs(out.icawinv(:) - refInv(:))) <= 1e-10 * max(abs(refInv(:))));
assert(isequal({out.chanlocs(out.icachansind).labels}, {EEGep.chanlocs([4 19 12 31]).labels}));
out = pop_select(EEGsub, 'trial', 1:2);
assert(isequal(out.icachansind, EEGsub.icachansind));
assert(isequal(out.icaweights, EEGsub.icaweights));
