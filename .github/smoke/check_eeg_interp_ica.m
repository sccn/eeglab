% A changed ICA input invalidates the decomposition, even for a partial epoch.
E = EEGep;
E.reject.gcompreject(1:2) = 1;
E.reject.icarejmanual = true(1, E.trials);
E.reject.rejmanual = true(1, E.trials);
E.stats.icakurt = ones(32, E.trials);
E.specicaact = ones(32, 1);
E.etc.ic_classification.ICLabel.classifications = ones(32, 7)/7;
E.dipfit = [];
short = pop_select(EEGep, 'trial', 1:2);
fields = {'icaweights', 'icasphere', 'icawinv', 'icaact', 'icachansind'};
rej = {'icarejjp', 'icarejkurt', 'icarejmanual', 'icarejthresh', 'icarejconst', 'icarejfreq'};
rej = [rej strcat(rej, 'E') {'gcompreject'}];
stats = {'icajp', 'icajpE', 'icakurt', 'icakurtE', 'compenta', 'compentr', ...
         'compkurta', 'compkurtr', 'compkurtdist'};
calls = {{1}, {{'FPz'}}, {[3 11 28]}, {{'F3' 'T7' 'PO4'}}, {[1 2]}, ...
         {1, 'spherical', [0 0.5]}, {1, 'invdist'}};
for k = 1:length(calls)
  inputEEG = E;
  if k == length(calls), inputEEG = short; end
  args = calls{k};
  names = 'FPz';
  if k == 3 || k == 4, names = 'F3 T7 PO4'; end
  expected = ['eeg_interp: ICA decomposition removed because interpolated channel(s) were used to compute it: ' ...
              names '. Subtract components before interpolating, or compute the ICA again.'];
  logtext = evalc('out = eeg_interp(inputEEG, args{:});');
  assert(length(strfind(logtext, 'ICA decomposition removed')) == 1);
  assert(isempty(strfind(logtext, 'ICA activities and weights mismatch')));
  assert(~isempty(strfind(regexprep(logtext, '\s+', ' '), expected)));
  plain = inputEEG;
  for f = fields, plain.(f{1}) = []; end
  plain.chaninfo.icachansind = [];
  logtext = evalc('ref = eeg_interp(plain, args{:});');
  assert(isempty(strfind(logtext, 'ICA decomposition removed')));
  assert(isequal(out.data, ref.data));
  assert(isempty(strfind(evalc('eeg_checkset(out);'), 'ICA activities and weights mismatch')));
  results = {out};
  if k == 1
    folder = tempname;
    mkdir(folder);
    pop_saveset(out, 'filename', 'interp.set', 'filepath', folder);
    results{2} = pop_loadset('filename', 'interp.set', 'filepath', folder);
    rmdir(folder, 's');
  end
  for result = results
    R = result{1};
    for f = [fields {'specicaact'}], assert(isempty(R.(f{1}))); end
    assert(isempty(R.chaninfo.icachansind));
    for f = rej, assert(~isfield(R.reject, f{1}) || isempty(R.reject.(f{1}))); end
    for f = stats, assert(~isfield(R.stats, f{1}) || isempty(R.stats.(f{1}))); end
    assert(~isfield(R.etc, 'ic_classification'));
    assert(~isfield(R.dipfit, 'model') || isempty(R.dipfit.model));
  end
end

% Compare the original samples even when the dataset was opened without data.
disk = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/', 'loadmode', 'info');
assert(ischar(disk.data) && ~isempty(disk.icaweights));
logtext = evalc('out = eeg_interp(disk, 3, ''spherical'');');
evalc('ref = eeg_interp(EEGep, 3, ''spherical'');');
assert(isequal(out.data, ref.data) && isempty(out.icaweights));
assert(length(strfind(logtext, 'ICA decomposition removed')) == 1);
logtext = evalc('out = eeg_interp(disk, 1, ''spherical'', [100 200]);');
assert(isequal(out.data, EEGep.data) && isequal(out.icaweights, EEGep.icaweights));
assert(isempty(strfind(logtext, 'ICA decomposition removed')));

% Empty ICA indices mean all channels. Report the number if the label is empty.
allchans = E;
allchans.icachansind = [];
allchans.chaninfo.icachansind = [];
allchans.chanlocs(1).labels = '';
logtext = evalc('out = eeg_interp(allchans, [3 1]);');
assert(isempty(out.icaweights));
assert(~isempty(strfind(regexprep(logtext, '\s+', ' '), 'used to compute it: 1 F3.')));

% Interpolating outside the ICA must preserve the original channel numbers.
B = EEGep;
B.icawinv = B.icawinv(2:32,:);
B.icaweights = pinv(B.icawinv);
B.icasphere = eye(31);
B.icachansind = 2:32;
B.icaact = [];
B = eeg_checkset(B);
logtext = evalc('out = eeg_interp(B, 1, ''spherical'');');
assert(isempty(strfind(logtext, 'ICA decomposition removed')));
assert(~isequal(out.data(1,:), B.data(1,:)));
for f = fields, assert(isequal(out.(f{1}), B.(f{1}))); end
assert(isequal(out.chaninfo.icachansind, 2:32));
assert(isequal(out.icaweights*out.icasphere*out.data(out.icachansind,:), ...
               B.icaweights*B.icasphere*B.data(B.icachansind,:)));
assert(isempty(strfind(evalc('eeg_checkset(out);'), 'ICA activities and weights mismatch')));

for ch = [1 28]
  reduced = pop_select(EEGep, 'nochannel', ch);
  logtext = evalc('out = eeg_interp(reduced, EEGep.chanlocs);');
  assert(isempty(strfind(logtext, 'ICA decomposition removed')));
  assert(isequal(out.icachansind, setdiff(1:32, ch)));
  assert(isequal(out.icaweights, reduced.icaweights));
end
% A range outside the recording also leaves the component spectra valid.
logtext = evalc('out = eeg_interp(E, 1, ''spherical'', [100 200]);');
assert(isequal(out.data, E.data));
for f = [fields {'specicaact'}], assert(isequal(out.(f{1}), E.(f{1}))); end
assert(isempty(strfind(logtext, 'ICA decomposition removed')));
assert(isempty(strfind(logtext, 'ICA activities and weights mismatch')));

for call = {{[]}, {2}, {EEGep.chanlocs(end:-1:1)}}
  args = call{1};
  logtext = evalc('out = eeg_interp(EEGep, args{:});');
  assert(isempty(strfind(logtext, 'ICA decomposition removed')));
  assert(isempty(strfind(logtext, 'ICA activities and weights mismatch')));
  assert(isequal(out.data(out.icachansind,:,:), EEGep.data));
  for f = fields(1:4), assert(isequal(out.(f{1}), EEGep.(f{1}))); end
  if ~isstruct(args{1}), assert(isequal(out.icachansind, EEGep.icachansind)); end
end
logtext = evalc('[out, com] = pop_interp(EEGep, 1, ''spherical'');');
assert(isempty(out.icaweights) && isempty(com));
assert(length(strfind(logtext, 'ICA decomposition removed')) == 1);
assert(isempty(strfind(logtext, 'ICA activities and weights mismatch')));
logtext = evalc('eeg_getdatact(pop_select(EEGep, ''nochannel'', 10), ''interp'', EEGep.chanlocs);');
assert(isempty(strfind(logtext, 'ICA decomposition removed')));
