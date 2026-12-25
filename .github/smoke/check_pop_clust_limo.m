% Affinity Propagation without LIMO should tell the user which extension to install.
ALLEEG = [EEGep EEGep EEGep];
[STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'clust', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'} {'index' 3 'subject' 'S03'}});
STUDY.etc.preclust.clustlevel = 1;
STUDY.etc.preclust.preclustparams = [];
STUDY.etc.preclust.preclustdata = double(EEGep.icawinv(:, STUDY.cluster(1).comps)');

oldpath = path;
limoDir = fileparts(which('eegplugin_limo'));
if ~isempty(limoDir), rmpath(limoDir); end
apDir = fileparts(which('apcluster'));
if ~isempty(apDir), rmpath(apDir); end
msg = '';
try
  pop_clust(STUDY, ALLEEG, 'algorithm', 'Affinity Propagation');
catch err
  msg = err.message;
end
path(oldpath);
assert(~isempty(strfind(msg, 'LIMO')), msg);
assert(isempty(strfind(msg, 'apcluster')));
