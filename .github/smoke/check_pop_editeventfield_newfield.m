% Replay the dialog answers on the sample recording.
folder = tempname;
mkdir(folder);
removeFolder = onCleanup(@() rmdir(folder, 's'));
fid = fopen(fullfile(folder, 'inputgui.m'), 'w');
fprintf(fid, 'function [answers, descriptions] = inputgui(varargin)\n');
fprintf(fid, 'answers = getappdata(0, ''eventFieldAnswers'');\n');
fprintf(fid, 'descriptions = getappdata(0, ''eventFieldDescriptions'');\n');
fclose(fid);
oldPath = path;
restorePath = onCleanup(@() path(oldPath));
addpath(folder, '-begin');
clear inputgui
clearAnswers = onCleanup(@() rmappdata(0, 'eventFieldAnswers'));
clearDescriptions = onCleanup(@() rmappdata(0, 'eventFieldDescriptions'));

original = EEG;
cases = {'newf', '5', 1, '', '5'
         'newf', '5', 2, '', 5
         'newf', 'go', 1, 'mydesc', 'go'
         'cond', '5', 2, 'd', 5
         'newf', '', 1, '', []
         'position', '', 1, '', []
         'cond', '', 1, '', []};
for k = 1:size(cases, 1)
  EEG = original;
  [name, value, kind, description, expected] = cases{k, :};
  if strcmp(name, 'cond')
    [EEG.event.condition] = deal(1);
  end
  fields = fieldnames(EEG.event);
  fields(ismember(fields, {'urevent', 'epoch'})) = [];
  answers = {};
  for j = 1:numel(fields)
    currentType = 1 + isnumeric(EEG.event(1).(fields{j}));
    answers = [answers {'', currentType, 0}];
  end
  setappdata(0, 'eventFieldAnswers', [answers {name, value, kind, 1, ''}]);
  setappdata(0, 'eventFieldDescriptions', [repmat({''}, 1, numel(fields)) {description}]);
  [out, com] = pop_editeventfield(EEG);
  if isempty(value)
    assert(isequaln(out.event, EEG.event));
    assert(isempty(strfind(com, [name 'type'])));
  else
    assert(isfield(out.event, name));
    assert(isequal({out.event.(name)}, repmat({expected}, 1, numel(EEG.event))));
    idx = find(strcmp(fieldnames(out.event), name));
    assert(isequal(out.eventdescription{idx}, description));
    if k <= 2
      eval(com);
      assert(isequaln(EEG.event, out.event));
    end
  end
end
clear restorePath inputgui clearAnswers clearDescriptions removeFolder

EEG = original;
[EEG.event.x] = deal(5);
EEG.event(2).x = '7';
EEG.event(3).x = [];
out = pop_editeventfield(EEG, 'xtype', 'Num');
assert(isequaln([out.event(1:3).x], [5 7 NaN]));
