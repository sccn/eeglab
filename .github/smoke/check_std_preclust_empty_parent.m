noica = EEGep;
noica.icaweights = [];
noica.icasphere = [];
noica.icawinv = [];
noica.icaact = [];
noica.icachansind = [];
noica = eeg_checkset(noica);
commands = {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'}};

% 1. ICA computed after the STUDY was created
[STUDY, ALLEEG] = std_editset([], [noica noica], 'name', 'preclust', 'updatedat', 'off', ...
  'commands', commands);
assert(isempty(STUDY.cluster(1).sets));
withoutica = ALLEEG;
for k = 1:2
  ALLEEG(k).icaweights = EEGep.icaweights * (1 + k/100);
  ALLEEG(k).icasphere = EEGep.icasphere;
  ALLEEG(k).icachansind = EEGep.icachansind;
  ALLEEG(k) = eeg_checkset(ALLEEG(k));
end
out = evalc('[S2, A2] = std_preclust(STUDY, ALLEEG, 1);');
assert(~isempty(strfind(out, 'parent cluster is empty')));
assert(size(S2.cluster(1).sets, 2) == 64);
assert(isequal(unique(S2.cluster(1).sets(:)), [1; 2]));
S3 = std_checkset(STUDY, ALLEEG);
assert(isequaln(S2.cluster, S3.cluster));

% 2. No dataset has ICA
try
  std_preclust(STUDY, withoutica, 1, {'dipoles' 'weight' 1});
  error('Expected an error for missing ICA');
catch err
  assert(~isempty(strfind(err.message, 'No ICA components found in the STUDY')));
  assert(isempty(strfind(err.message, 'design')));
end

% 3. Only the third dataset lacks ICA
withica = ALLEEG;
[STUDY, ALLEEG] = std_editset([], [withica noica], 'name', 'preclust', 'updatedat', 'off', ...
  'commands', [commands {{'index' 3 'subject' 'S03'}}]);
assert(isequal(size(STUDY.cluster(1).sets), [1 64]));
try
  std_preclust(STUDY, ALLEEG, 1, {'dipoles' 'weight' 1});
  error('Expected an error for missing components');
catch err
  assert(~isempty(strfind(err.message, 'Dataset(s) 3')));
  assert(isempty(strfind(err.message, 'design')));
end

% 4. A populated parent cluster is left alone
[STUDY, ALLEEG] = std_editset([], withica, 'name', 'preclust', 'updatedat', 'off', ...
  'commands', commands);
out = evalc('[S2, A2] = std_preclust(STUDY, ALLEEG, 1);');
assert(isempty(strfind(out, 'parent cluster is empty')));
assert(isequaln(STUDY.cluster, S2.cluster));
