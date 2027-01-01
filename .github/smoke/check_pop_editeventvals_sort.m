refEpoch = [EEGep.event.epoch];
refLat = [EEGep.event.latency];
EEGrev = EEGep;
EEGrev.event = EEGrev.event(end:-1:1);
EEGrev = eeg_checkset(EEGrev, 'eventconsistency');
assert(isequal([EEGrev.event.epoch], refEpoch) && isequal([EEGrev.event.latency], refLat));
EEGrev2 = eeg_checkset(EEGrev, 'eventconsistency');
assert(isequal(EEGrev2.event, EEGrev.event));
EEGs = EEGep;
EEGs.event = EEGs.event(1:4);
tmpep = [2 2 1 1];
tmplat = [200 100 200 100];
for iEv = 1:4
  EEGs.event(iEv).epoch = tmpep(iEv);
  EEGs.event(iEv).latency = tmplat(iEv);
end
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 0 'latency' 0});
assert(isequal([EEGo.event.epoch], [1 1 2 2]) && isequal([EEGo.event.latency], [100 200 100 200]));
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 0 'latency' 1});
assert(isequal([EEGo.event.epoch], [1 1 2 2]) && isequal([EEGo.event.latency], [200 100 200 100]));
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 1 'latency' 0});
assert(isequal([EEGo.event.epoch], [2 2 1 1]) && isequal([EEGo.event.latency], [100 200 100 200]));
EEGo = pop_editeventvals(EEGs, 'sort', {'epoch' 1 'latency' 1});
assert(isequal([EEGo.event.epoch], [2 2 1 1]) && isequal([EEGo.event.latency], [200 100 200 100]));
EEGo = pop_editeventvals(EEGs, 'sort', {'latency' 1});
assert(isequal([EEGo.event.latency], [200 200 100 100]));

if ~exist('OCTAVE_VERSION', 'builtin')
  check_sort_callback(EEGs);
end

function check_sort_callback(EEGs)
  % Recreate the former sort controls for the callback still in the editor.
  fig = figure('visible', 'off');
  cleanupFig = onCleanup(@() delete(fig));
  uicontrol(fig, 'style', 'edit', 'tag', 'numval', 'string', '1');
  fields = fieldnames(EEGs.event);
  fields(strcmp(fields, 'urevent')) = [];
  choices = [{'No field selected'}; fields];
  first = uicontrol(fig, 'style', 'popupmenu', 'tag', 'listbox1', ...
    'string', choices, 'value', find(strcmp(choices, 'epoch')));
  second = uicontrol(fig, 'style', 'popupmenu', 'tag', 'listbox2', ...
    'string', choices, 'value', find(strcmp(choices, 'latency')));
  order1 = uicontrol(fig, 'style', 'checkbox', 'tag', 'order1');
  order2 = uicontrol(fig, 'style', 'checkbox', 'tag', 'order2');
  initial = {EEGs {}};
  t = timer('ExecutionMode', 'fixedSpacing', 'Period', 0.1, 'TimerFcn', @acknowledge_sort);
  cleanupTimer = onCleanup(@() cleanup_sort_timer(t));
  start(t);
  for d1 = 0:1
    for d2 = 0:1
      fig.UserData = initial;
      order1.Value = d1;
      order2.Value = d2;
      args = {'epoch' d1 'latency' d2};
      expected = pop_editeventvals(EEGs, 'sort', args);
      pop_editeventvals('sort');
      assert(isequal(fig.UserData{1}.event, expected.event));
      assert(isequal(fig.UserData{2}, {'sort', args}));
    end
  end
  fig.UserData = initial;
  second.Value = 1;
  expected = pop_editeventvals(EEGs, 'sort', {'epoch' 1});
  pop_editeventvals('sort');
  assert(isequal(fig.UserData{1}.event, expected.event));

  fig.UserData = initial;
  first.Value = 1;
  second.Value = find(strcmp(choices, 'latency'));
  pop_editeventvals('sort');
  assert(isequaln(fig.UserData, initial));
end

function acknowledge_sort(t, ~)
  dlg = findall(0, 'type', 'figure', 'name', 'Warning');
  msg = findall(dlg, 'style', 'text', 'string', 'Sorting done');
  if ~isempty(msg)
    % The first tick may precede waitfor in questdlg2, so change UserData on every tick.
    set(ancestor(msg, 'figure'), 'userdata', t.TasksExecuted);
  end
end

function cleanup_sort_timer(t)
  stop(t);
  delete(t);
end
