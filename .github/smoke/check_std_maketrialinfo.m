% Duplicate time-locking events cannot supply a missing epoch's label.
S = struct('subject', {{'S1'}}, 'datasetinfo', struct('subject', 'S1', ...
  'condition', 'task', 'group', '', 'session', 1, 'index', 1), ...
  'changrp', [], 'cluster', [], 'design', []);
A = struct('trials', 2, 'srate', 250, 'xmin', -0.2, 'xmax', 0.2, 'pnts', 101);
cases = {
  [76 152 152], {}                  % Both exact matches in epoch 2
  [76 156 156], {}                  % Both fallback matches in epoch 2
  [55 152 152], {}                  % Enough exact matches to prevent widening
  [51 152],     {'left', 'right'}
  [51 152 152], {'response', 'left'} % First match per epoch
  [55 152],     {'left', 'right'}   % 16 ms qualifies
  [56 152],     {}                  % 20 ms does not
};
for k = 1:size(cases, 1)
  samples = cases{k, 1};
  expected = cases{k, 2};
  if numel(samples) == 3
    A.event = struct('epoch', {1, 2, 2}, 'latency', num2cell(samples), ...
      'type', {'response', 'left', 'right'});
    A.epoch = struct('event', {1, [2 3]});
  else
    A.event = struct('epoch', {1, 2}, 'latency', num2cell(samples), ...
      'type', {'left', 'right'});
    A.epoch = struct('event', {1, 2});
  end

  msg = evalc('[T, r] = std_maketrialinfo(S, A);');
  if isempty(expected)
    assert(isempty(r{1}), 'Unexpected labels for %s', mat2str(samples));
    assert(~isfield(T.datasetinfo, 'trialinfo') || isempty(T.datasetinfo.trialinfo));
    assert(~isempty(strfind(msg, 'epoch lacks a matching event')));
    assert(~isempty(strfind(msg, 'trial info ignored')));
  else
    assert(isequal({r{1}.type}, expected), 'Wrong labels for %s', mat2str(samples));
    assert(isequal({T.datasetinfo.trialinfo.type}, expected));
  end

  if k == 1
    msg = evalc('[T, r] = std_maketrialinfo([], A);');
    assert(isempty(r{1}) && isempty(T));
    assert(~isempty(strfind(msg, 'trial info ignored')));
  end
end
