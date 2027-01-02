% Closing the flagged component question must stop before projection (#1507).
if exist('OCTAVE_VERSION', 'builtin')
  fprintf('Skipping check_pop_subcomp_close on Octave (no timer)\n');
  return;
end
Z = EEGep;
Z.reject.gcompreject = zeros(1, size(Z.icaweights, 1));
F = Z;
F.reject.gcompreject(1) = 1;
for action = {'Cancel', 'Close'}
  checkDismissal(F, action{1});
  checkDismissal([Z F], action{1});
end

function checkDismissal(X, action)
  existing = findall(groot, 'Type', 'figure');
  t = timer('ExecutionMode', 'fixedSpacing', 'Period', 0.2, ...
    'TimerFcn', {@answer, existing, action, tic}, 'UserData', cell(0, 2));
  cleanup = onCleanup(@() finish(t, existing));
  start(t);
  [output, OUT, com] = evalc('pop_subcomp(X)');
  dialogs = t.UserData;
  assert(isequal(dialogs(:,1), {'Remove components from data'}), ...
    '%s prompted: %s', action, strjoin(dialogs(:,1), ', '));
  assert(all(ismember({'Cancel', 'Yes'}, dialogs{1,2})));
  assert(isequaln(OUT, X) && isempty(com));
  assert(~contains(output, 'Computing projection'));
end

function answer(t, ~, existing, action, started)
  for fig = setdiff(findall(groot, 'Type', 'figure'), existing)'
    labels = get(findall(fig, 'Style', 'pushbutton'), 'String');
    if toc(started) > 30
      t.UserData(end+1,:) = {'timeout', labels};
      delete(fig);
    elseif ~strcmp(fig.Visible, 'on')
      continue;
    elseif ~isappdata(fig, 'seenByTimer')
      % Let questdlg2 enter waitfor before changing UserData.
      setappdata(fig, 'seenByTimer', true);
    elseif ismember('Cancel', labels) && isempty(fig.UserData)
      t.UserData(end+1,:) = {fig.Name, labels};
      if size(t.UserData, 1) == 1 && strcmp(action, 'Close')
        close(fig);
      else
        fig.UserData = 'Cancel';
      end
    end
  end
end

function finish(t, existing)
  if isvalid(t)
    stop(t);
    delete(t);
  end
  delete(setdiff(findall(groot, 'Type', 'figure'), existing));
end
