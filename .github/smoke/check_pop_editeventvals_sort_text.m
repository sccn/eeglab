% Text fields sort by name, and no event is lost
nEv = length(EEG.event);
types = {EEG.event.type};
lats = [EEG.event.latency];
EEGo = pop_editeventvals(EEG, 'sort', {'type' 0});
assert(length(EEGo.event) == nEv && isequal({EEGo.event.type}, sort(types)));
EEGo = pop_editeventvals(EEG, 'sort', {'type' 1});
sorted = sort(types);
assert(isequal({EEGo.event.type}, sorted(end:-1:1)));
for d1 = 0:1
  for d2 = 0:1
    EEGo = pop_editeventvals(EEG, 'sort', {'type' d1 'latency' d2});
    names = {'rt' 'square'};
    if d1, names = names([2 1]); end
    expected = [];
    for iName = 1:2
      tmp = sort(lats(strcmp(types, names{iName})));
      if d2, tmp = tmp(end:-1:1); end
      expected = [expected tmp];
    end
    assert(isequal([EEGo.event.latency], expected));
  end
end
EEGo = pop_editeventvals(EEG, 'sort', {'latency' 0});
assert(isequal([EEGo.event.latency], sort(lats)));
% values of the four events, expected order after an increasing sort
cases = {
  {'square' '' 'rt' 'square'}, [2 3 1 4]
  {[] 'square' 'rt' 'square'}, [1 3 2 4]
  {'square' 2 'rt' 10},        [4 2 3 1]
  {2 'square' 'rt' 10},        [4 1 3 2]
  {3 [] 1 2},                  [2 3 4 1]
  {[] 3 1 2},                  [1 3 4 2]
};
for iCase = 1:size(cases, 1)
  EEGs = EEG;
  EEGs.event = struct('type', cases{iCase, 1}, 'latency', {10 20 30 40});
  EEGo = pop_editeventvals(EEGs, 'sort', {'type' 0});
  assert(isequal([EEGo.event.latency]/10, cases{iCase, 2}));
end
EEGo = pop_editeventvals(EEG, 'sort', {'position' 0});
assert(length(EEGo.event) == nEv);

% A label in a single cell stays wrapped in the event, for either sort key.
EEGs = EEG;
EEGs.event = EEG.event(1:4);
[EEGs.event.condition] = deal({'beta'}, {'charlie'}, {'alpha'}, {'delta'});
[EEGs.event.block] = deal(2, 1, 2, 1);
EEGo = pop_editeventvals(EEGs, 'sort', {'condition' 0});
assert(isequaln(EEGo.event, EEGs.event([3 1 2 4])));
EEGo = pop_editeventvals(EEGs, 'sort', {'block' 0 'condition' 0});
assert(isequaln(EEGo.event, EEGs.event([2 4 3 1])));

% Unsupported values report the failure and keep the original order.
[EEGs.event.condition] = deal(struct('value', 1));
msg = evalc('EEGo = pop_editeventvals(EEGs, ''sort'', {''condition'' 0});');
assert(~isempty(strfind(msg, 'Sorting failed. Check that selected fields contain uniform value format.')));
assert(isequaln(EEGo.event, EEGs.event));

% MATLAB dates, durations and categories sort by their native values.
if ~exist('OCTAVE_VERSION', 'builtin')
  values = [3 1 2 1];
  keys = {datetime(2020, 1, values), seconds(values), categorical(values)};
  for iKey = 1:length(keys)
    for iEv = 1:4
      EEGs.event(iEv).condition = keys{iKey}(iEv);
    end
    EEGo = pop_editeventvals(EEGs, 'sort', {'condition' 0 'latency' 0});
    assert(isequaln(EEGo.event, EEGs.event([2 4 3 1])));
  end
end
