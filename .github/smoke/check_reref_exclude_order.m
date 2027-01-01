% Repeated or unordered 'exclude' entries give the same result as the sorted unique list (issue 1495).
d = [1;10;100;1000;10000;100000];
assert(isequal(reref(d, 5, 'exclude', 2), [-9999;10;-9900;-9000;90000]));
assert(isequal(reref(d, 5, 'exclude', [2 2]), reref(d, 5, 'exclude', 2)));
assert(isequal(reref(d, 4, 'exclude', [2 3]), [-999;10;100;9000;99000]));
assert(isequal(reref(d, 4, 'exclude', [3 2]), reref(d, 4, 'exclude', [2 3])));
assert(isequal(reref(d, [4 6], 'exclude', [3 2 3]), reref(d, [4 6], 'exclude', [2 3])));

% ICA on channels 1, 2, 3, 4 and 6 is kept when excluded channel 5 is repeated.
EEG6 = pop_select(EEGep, 'channel', 1:6, 'trial', 1:2);
EEG6.icachansind = [1 2 3 4 6];
EEG6.icasphere = eye(5);
EEG6.icaweights = eye(5) + 0.1*ones(5);
EEG6.icawinv = inv(EEG6.icaweights);
EEG6.icaact = [];
EEG6 = eeg_checkset(EEG6);
refs = {[], 2};
for k = 1:length(refs)
  [ONE, comOne] = pop_reref(EEG6, refs{k}, 'exclude', 5);
  [TWO, comTwo] = pop_reref(EEG6, refs{k}, 'exclude', [5 5]);
  assert(~isempty(ONE.icaweights));
  assert(isequal(TWO.data, ONE.data));
  assert(isequal(TWO.icaweights, ONE.icaweights));
  assert(isequal(TWO.icasphere, ONE.icasphere));
  assert(isequal(TWO.icawinv, ONE.icawinv));
  assert(isequal(TWO.icachansind, ONE.icachansind));
  assert(isequal({TWO.chanlocs.ref}, {ONE.chanlocs.ref}));
  assert(~isempty(strfind(comTwo, '[5 5]')));
end
