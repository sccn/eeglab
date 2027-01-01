% Remove all trials in the middle recording only, using real sample epochs.
eeglab_options;
restoreOptions = onCleanup(@() pop_editoptions('option_storedisk', option_storedisk, ...
    'option_parallel', option_parallel, 'option_savetwofiles', option_savetwofiles));
pop_editoptions('option_storedisk', 1, 'option_parallel', 0, 'option_savetwofiles', 1);
eeglab_options;
assert(option_storedisk && option_savetwofiles);
folder = tempname;
mkdir(folder);
cleanupDir = onCleanup(@() rmdir(folder, 's'));
for k = 1:3
    n = 4;
    if k == 2, n = 2; end
    tmp = pop_select(EEGep, 'trial', 1:n);
    tmp.subject = sprintf('s%02d', k);
    tmp.setname = tmp.subject;
    tmp.session = 1;
    original(k) = pop_saveset(tmp, 'filename', [tmp.subject '.set'], 'filepath', folder);
end
fields = {'subject','session','condition','group','run','filename','filepath'};
study.datasetinfo = rmfield(original, setdiff(fieldnames(original), fields));
study = std_checkset(study, original);
study.design(1).cases.value = {original.subject};

% Appending or importing a single dataset must preserve the selection.
merged = pop_mergeset(original, 1:3, 0);
[stored, current, idx] = pop_newset(original, merged, 1:3, 'setname', 'merged', 'gui', 'off');
assert(idx == 4 && strcmp(current.setname, 'merged') && isequaln(stored(1:3), original));

params = {'notrial', 1:2, 'erroronempty', 'off'};
before = dir(fullfile(folder, 's02.*'));
assert(numel(before) == 2);
for k = 1:2
    fid = fopen(fullfile(folder, before(k).name), 'rb');
    bytes{k} = fread(fid, Inf, '*uint8');
    fclose(fid);
end
logText = evalc('[kept, com, removed] = eeg_eval(''pop_select'', original, ''params'', params);');
assert(~isempty(strfind(logText, 's02.set')));
assert(isequal([kept.trials], [2 2]) && isequal({kept.subject}, {'s01','s03'}));
assert(isequal([removed.index], 2) && strcmp(removed.filename, 's02.set'));
assert(isequal(removed, kept(1).etc.removed_datasets));
assert(isequal(removed, kept(2).etc.removed_datasets));
assert(isequal(removed, getappdata(0, 'eeglab_removed_datasets')));
updated = std_checkset(study, kept);
assert(isequal([updated.datasetinfo.index], [1 2]));
assert(isequal(updated.subject, {'s01','s03'}));
assert(isequal(updated.design(1).cases.value, updated.subject));
assert(strcmp(updated.etc.removed_datasets.subject, 's02'));
design = std_makedesign(study, kept, 1, 'subjselect', study.subject, 'delfiles', 'off');
assert(isequal(design.design(1).cases.value, updated.subject));
trialStudy = std_maketrialinfo(study, kept);
design = std_makedesign(trialStudy, kept, 1, 'subjselect', {'s03','s02','s01'});
assert(isequal(design.design(1).cases.value, {'s03','s01'}));
for source = {study, trialStudy}
    try
        std_makedesign(source{1}, kept, 1, 'subjselect', {'s02'});
        error('A removed subject must not select the entire STUDY');
    catch err
        assert(strcmp(err.identifier, 'std_makedesign:noSubjects'));
    end
end
[stored, current, idx] = pop_newset(original, kept, 1:3, 'groupremoval', 1);
assert(isequal(idx, 1:2) && isequal({stored.subject}, updated.subject));
assert(isequal({stored.saved}, {kept.saved}) && isequal({current.saved}, {kept.saved}));

% The survivors now also have two trials on disk. Use a fresh four trial input.
tmp = pop_select(EEGep, 'trial', 1:4);
tmp.subject = 's04';
fresh = pop_saveset(tmp, 'filename', 's04.set', 'filepath', folder);
one = eeg_eval('pop_select', [fresh original(2)], 'params', params);
assert(isscalar(one) && isnumeric(one.data) && strcmp(one.saved, 'yes'));
one = pop_reref(one, []);
assert(~isempty(one.data));
lastwarn('');
ALLEEG = [original(2) kept(1)];
CURRENTSET = 1:2;
EEG = ALLEEG;
[EEG, operation] = eeg_eval('pop_select', EEG, 'params', params);
[~, id] = lastwarn;
assert(strcmp(id, 'eeg_eval:all_empty') && isstruct(EEG) && isempty(EEG));
assert(isempty(pop_fusechanrej(EEG)));
removed = getappdata(0, 'eeglab_removed_datasets');
assert(isequal([removed.index], [1 2]));
emptyStudy = std_checkset(study, EEG);
assert(isempty(emptyStudy.datasetinfo) && isempty(emptyStudy.design(1).cases.value));

% With no dataset left to hold history, the session must still replay the operation.
global ALLCOM LASTCOM
previousHistory = ALLCOM;
previousCommand = LASTCOM;
ALLCOM = {};
LASTCOM = operation;
eeglab_new;
commands = ALLCOM;
ALLCOM = previousHistory;
LASTCOM = previousCommand;
assert(isempty(ALLEEG) && CURRENTSET == 0 && isempty(EEG.data));
assert(numel(commands) == 2 && strcmp(commands{2}, operation));
ALLEEG = [original(2) kept(1)];
EEG = ALLEEG;
CURRENTSET = 1:2;
eval(commands{2});
eval(commands{1});
assert(isempty(ALLEEG) && CURRENTSET == 0 && isempty(EEG.data));
for k = 1:2
    fid = fopen(fullfile(folder, before(k).name), 'rb');
    assert(isequal(bytes{k}, fread(fid, Inf, '*uint8')));
    fclose(fid);
end
untouched = pop_loadset('filename', 's02.set', 'filepath', folder);
assert(untouched.pnts == original(2).pnts && untouched.trials == 2);
