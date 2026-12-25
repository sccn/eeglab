% Stop at the missing measures check, before LIMO processes the sample data.
[STUDY, ALLEEG] = std_editset([], [EEGep EEGep], 'name', 'limo', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01' 'group' 'A'} {'index' 2 'subject' 'S02' 'group' 'B'}});
studyDir = tempname;
mkdir(studyDir);
STUDY.filepath = studyDir;
STUDY.filename = 'limo.study';
oldDir = pwd;

args = {{'verbose', 'noGUI'}, {'dat', 'verbose', 'noGUI'}, ...
  {'verbose', 'noGUI'}, {'ow_chanlocfile', 'yes', 'verbose', 'noGUI'}};
if ~exist('OCTAVE_VERSION', 'builtin')
  args{5} = {'method', 'WLS'}; % Interactive control
end

% Count and delete figures immediately so a modal dialog cannot hang the test.
oldFcn = get(0, 'DefaultFigureCreateFcn');
set(0, 'DefaultFigureCreateFcn', ...
  'setappdata(0, ''limo_nfig'', getappdata(0, ''limo_nfig'')+1); delete(gcbo);');
for k = 1:length(args)
  data = ALLEEG;
  if k == 3
    data(2).chanlocs = [];
  elseif k == 4
    save(fullfile(studyDir, 'limo_chanlocs.mat'), 'studyDir');
  end
  setappdata(0, 'limo_nfig', 0);
  msg{k} = '';
  out{k} = evalc('try, pop_limo(STUDY, data, args{k}{:}); catch err, msg{k} = err.message; end');
  nfig(k) = getappdata(0, 'limo_nfig');
end
set(0, 'DefaultFigureCreateFcn', oldFcn);
rmappdata(0, 'limo_nfig');
cd(oldDir);
rmdir(studyDir, 's');

for k = 1:4
  assert(nfig(k) == 0, 'noGUI case %d opened %d figures', k, nfig(k));
  assert(~isempty(strfind(msg{k}, 'Measures must be computed first')), msg{k});
end
assert(~isempty(strfind(out{1}, 'groups of subjects')));
assert(~isempty(strfind(out{2}, 'groups of subjects')));
assert(~isempty(strfind(out{3}, 'channel location')));
if ~exist('OCTAVE_VERSION', 'builtin')
  assert(nfig(5) > 0);
end
