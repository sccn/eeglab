function check_std_precomp_blank_subject
% Channel ERP files must have a basename even when the STUDY subject is blank.
if exist('OCTAVE_VERSION', 'builtin')
  return % std_savedat requires datetime
end
check_case('S01', {[], []}, {'_ses-01.daterp', 'S02.daterp'});
check_case('', {[], []}, {'_ses-01.daterp', 'S02.daterp'});
check_case('S01', {'day1am', 'day1am'}, {'_ses-day1am.daterp', 'S02.daterp'});
check_case('S01', {1, 2}, {'_ses-01.daterp', 'S02_ses-02.daterp'});
check_case('S01', {[], []}, {'_demo.daterp', 'S02_demo.daterp'}, 'bids', 'on');
end

function check_case(firstSubject, sessions, names, varargin)
parent = tempname;
folder = fullfile(parent, 'sample3');
mkdir(folder);
cleanup = onCleanup(@() rmdir(parent, 's'));
subjects = {firstSubject, 'S02'};
values = [2 8];
for j = 1:2
  E = eeg_emptyset;
  E.setname = sprintf('record%d', j);
  E.filename = [E.setname '.set'];
  E.filepath = folder;
  E.subject = subjects{j};
  E.session = sessions{j};
  E.condition = char(96+j);
  E.nbchan = 2;
  E.srate = 100;
  E.pnts = 20;
  E.xmin = -.05;
  E.xmax = .14;
  E.times = -50:10:140;
  E.trials = 4;
  E.data = ones(2, 20, 4)*values(j);
  E.chanlocs = struct('labels', {'Cz', 'Pz'});
  for m = 1:4
    E.event(m).type = 'stim';
    E.event(m).rating = j;
    E.event(m).face = char(120+mod(m, 2));
    E.event(m).latency = 6+(m-1)*20;
    E.event(m).epoch = m;
  end
  A(j) = eeg_checkset(E, 'eventconsistency');
end

[T, A] = std_editset([], A, 'name', 'demo');
T.filepath = folder;
T.filename = 'demo.study';
T.task = 'demo';
if ~isempty(firstSubject)
  T.datasetinfo(1).subject = '';
end
[T, A] = std_checkset(T, A);
T = std_makedesign(T, A, 1, 'variable1', 'condition', 'subjselect', {'', 'S02'});
for j = 1:2
  T.datasetinfo(j).trialinfo = struct('rating', num2cell(j*ones(1, 4)), ...
    'face', {'x', 'y', 'x', 'y'});
end
T = std_makedesign(T, A, 1, 'variable1', '', 'variable2', '', 'subjselect', T.subject);
[T, A] = std_precomp(T, A, {'Cz'}, 'erp', 'on', 'savetrials', 'on', 'recompute', 'on', varargin{:});

assert(~isfile([folder '.daterp']));
files = dir(fullfile(folder, '*.daterp'));
assert(isequal(sort({files.name}), sort(names)));
for j = 1:2
  saved = load(fullfile(folder, names{j}), '-mat');
  assert(isequal({A(j).chanlocs.labels}, {'Cz', 'Pz'}));
  assert(isequal([A(j).event.latency], [6 26 46 66]));
  assert(all(strcmp({A(j).event.type}, 'stim')));
  assert(strcmp([A(j).event.face], 'yxyx'));
  assert(isequal(saved.datafiles, {fullfile(folder, A(j).filename)}));
  assert(isequal(saved.labels, {'Cz', 'Pz'}));
  assert(isequal(saved.times(:)', -50:10:140));
  assert(isequal(saved.chan1, repmat(values(j), 20, 4)));
  assert(isequal([saved.trialinfo.rating], repmat(j, 1, 4)));
  assert(strcmp([saved.trialinfo.face], 'xyxy'));
  assert(all(strcmp({saved.trialinfo.subject}, T.datasetinfo(j).subject)));
  assert(all(strcmp({saved.trialinfo.condition}, A(j).condition)));
end

% The BIDS case checks task filenames only. std_erpplot has no task option.
if ~isempty(varargin)
  return
end
[T, C, t] = std_erpplot(T, A, 'channels', {'Cz'}, 'noplot', 'on');
assert(isequal({T.datasetinfo.subject}, {'', 'S02'}));
assert(isequal({A.subject}, subjects));
assert(isequal(t(:)', -50:10:140));
assert(iscell(C) && numel(C) == 1 && isequal(C{1}, repmat(values, 20, 1)));
end
