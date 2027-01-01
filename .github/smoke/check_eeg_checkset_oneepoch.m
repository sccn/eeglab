% Only an explicit, valid record identifies one epoch.
TWO = pop_epoch(EEG, {'square'}, [-0.25 0.5], 'eventindices', [1 4]);
ONE = pop_epoch(EEG, {'square'}, [-0.25 0.5], 'eventindices', 1);
selected = pop_select(TWO, 'trial', 1);
record = ONE.etc.oneepoch;

for dataset = {ONE, selected, EEG, TWO, EEGep}
  src = dataset{1};
  note = evalc('out = eeg_checkset(src);');
  assert(isempty(strfind(note, 'oneepoch')));
  assert(isequaln(out.etc, src.etc));
  assert(isequaln(out.data, src.data) && isequaln(out.event, src.event));
  assert(isequal(out.times, src.times) && out.xmin == src.xmin && out.xmax == src.xmax);
  if isfield(src.etc, 'oneepoch')
    assert(isequal(eeg_epochtimes(out), TWO.times));
  end
end
assert(isequal(selected.etc.oneepoch, record));

% Test the value as well as the reason given for its removal.
bad = {'text', [], NaN, {record}, rmfield(record, 'xmin'), rmfield(record, 'srate'), ...
       [record record], record([])};
reasons = repmat({'it is not a structure with xmin, xmax, pnts and srate'}, size(bad));
invalid = {'xmin', 'text'; 'xmin', []; 'xmin', NaN; 'xmin', complex(record.xmin, 0.001); ...
           'xmin', true; 'xmin', [0 1]; 'xmax', Inf; 'pnts', NaN; 'srate', -Inf};
for k = 1:size(invalid, 1)
  field = invalid{k, 1};
  r = record;
  r.(field) = invalid{k, 2};
  bad{end+1} = r;
  reasons{end+1} = ['its field ' field ' is not one finite number'];
end
for k = 1:numel(bad)
  src = ONE;
  src.etc.oneepoch = bad{k};
  note = evalc('out = eeg_checkset(src);');
  assert(~isfield(out.etc, 'oneepoch'));
  assert(isequaln(out.data, ONE.data) && isequaln(out.event, ONE.event));
  assert(~isempty(strfind(note, ['EEG.etc.oneepoch removed, ' reasons{k}])));
  assert(isempty(strfind(note, 'data changed')));
end

% An absent record, a valid record and multiple epochs need no explanation.
for dataset = {EEG, ONE, TWO}
  [~, reason] = eeg_epochtimes(dataset{1});
  assert(isempty(reason));
end

% A valid record can become stale when the data change.
changed = ONE;
changed.etc.oneepoch.srate = ONE.srate * 2;
limits = ONE;
limits.etc.oneepoch.xmax = record.xmax + 1;
boundary = ONE;
boundary.event(end+1) = ONE.event(1);
boundary.event(end).type = 'boundary';
boundary.event(end).latency = 10.5;
cases = {changed, 'the number of points or the sampling rate of the data changed'; ...
         limits, 'its time limits do not match its number of points'; ...
         boundary, 'the data contain a boundary event'};
for k = 1:size(cases, 1)
  [times, reason] = eeg_epochtimes(cases{k, 1});
  assert(isempty(times) && strcmp(reason, cases{k, 2}));
end

for value = {[], '', 'text', 42, {record}, [ONE.etc ONE.etc], ONE.etc([])}
  src = ONE;
  src.etc = value{1};
  note = evalc('out = eeg_checkset(src);');
  assert(isstruct(out.etc) && isscalar(out.etc) && ~isfield(out.etc, 'oneepoch'));
  if isempty(value{1})
    assert(~isfield(out.etc, 'previous_etc') && isempty(strfind(note, 'EEG.etc')));
  else
    assert(isequaln(out.etc.previous_etc, value{1}));
    assert(numel(strfind(note, 'previous_etc')) == 1);
  end
end

% Check the original start before eeg_checkset resets it to zero.
for offset = [0 0.49 0.5 -0.5]
  src = ONE;
  src.xmin = record.xmin + offset / ONE.srate;
  out = eeg_checkset(src);
  assert(isfield(out.etc, 'oneepoch') == (abs(offset) < 0.5));
end
src = ONE;
src.xmin = -1;
note = evalc('out = eeg_checkset(src);');
assert(~isfield(out.etc, 'oneepoch'));
assert(~isempty(strfind(note, 'its start time differs from EEG.xmin')));

% At 1000 Hz, subtracting the starts can round a half sample down.
epoch1000 = pop_epoch(pop_resample(EEG, 1000), {'square'}, [-0.5 0.5], 'eventindices', 4);
for offset = [-0.5 0.5 -0.49 0.49]
  out = pop_editset(epoch1000, 'xmin', -0.5 + offset / 1000);
  assert(isfield(out.etc, 'oneepoch') == (abs(offset) < 0.5));
  points = 101:201;
  if abs(offset) < 0.5
    points = 601:701;
  end
  corrected = pop_rmbase(out, [100 200]);
  reference = pop_rmbase(epoch1000, [], points);
  assert(isequal(corrected.data, reference.data));
end

% Round trip a dataset in the older format without a record.
legacy = ONE;
legacy.etc = rmfield(legacy.etc, 'oneepoch');
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
note = evalc('pop_saveset(legacy, ''filename'', ''old.set'', ''filepath'', folder);');
note = [note evalc('out = pop_loadset(''filename'', ''old.set'', ''filepath'', folder);')];
note = [note evalc('out = eeg_checkset(out);')];
clear cleanup
assert(isempty(strfind(note, 'oneepoch')));
assert(out.xmin == 0 && ~isfield(out.etc, 'oneepoch'));
assert(isequaln(out.data, ONE.data) && isequaln(out.event, ONE.event));

src = EEG;
src.xmin = -1;
out = eeg_checkset(src);
assert(~isfield(out.etc, 'oneepoch'));
out = eeg_epoch2continuous(TWO);
assert(out.trials == 1 && ~isfield(out.etc, 'oneepoch'));

TWO.etc.oneepoch = record;
note = evalc('out = eeg_checkset(TWO);');
assert(~isfield(out.etc, 'oneepoch'));
assert(~isempty(strfind(note, 'the dataset has several epochs')));
out = eeg_checkset([ONE TWO]);
assert(isequal(out(1).etc.oneepoch, record) && ~isfield(out(2).etc, 'oneepoch'));
