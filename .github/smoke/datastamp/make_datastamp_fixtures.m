% Write the small files read by check_datastamp.py (MATLAB only, run once from
% the EEGLAB folder after "eeglab nogui"). The data are the first channels and
% trials of sample_data/eeglab_data_epochs_ica.set, with one NaN per dataset.
function make_datastamp_fixtures()

folder = fileparts(mfilename('fullpath'));
EEG = pop_loadset('filename', 'eeglab_data_epochs_ica.set', 'filepath', 'sample_data/');
E1 = pop_select(EEG, 'channel', 1:4, 'trial', 1:3, 'time', [-0.2 0.3]);
E1.icasphere = eye(4);
E1.icaweights = EEG.icaweights(1:4, 1:4);
E1.icawinv = pinv(E1.icaweights);
E1.icachansind = 1:4;
E1.icaact = [];
E1.history = '';
E1.chanlocs(1).labels = [ 'C' char(233) ];
E2 = E1;
E1.data(2, 5, 1) = NaN;
E2.data = E2.data * 1.25;
E2.data(3, 7, 2) = NaN;
E2.reject.gcompreject = [0 1 0 0];
E2.chaninfo.topoplot = { 'plotchans' 1:3 'gridscale' 40 };
E1 = pop_saveset(E1, 'filename', 'S01.set', 'filepath', folder, 'savemode', 'onefile');
E2 = pop_saveset(E2, 'filename', 'S02.set', 'filepath', folder, 'savemode', 'twofiles');
pause(4); % file dates younger than 3 seconds are written 0 in the stamp

labels = { E1.chanlocs.labels };
sub = fullfile(folder, 'sub_v6');
std_erp([E1 E2], 'channels', labels, 'interp', E1.chanlocs, 'rmbase', [-100 0], ...
  'rmcomps', { [] 2 }, 'savetrials', 'on', 'fileout', sub, 'recompute', 'on');
std_spec(E1, 'channels', labels, 'specmode', 'fft', 'savetrials', 'on', 'winsize', 8, 'rmcomps', { [] }, ...
  'ft_freqanalysis_opt', { 'fooof' struct('power_line', '60') }, 'fileout', sub, 'recompute', 'on');
std_topo(E2, 1:3, 'recompute', 'on');

% settings of the scalp maps given as MATLAB strings, in both versions of .set files
E3 = pop_select(E1, 'trial', 1, 'time', [0 0.05]);
E3.chaninfo.nosedir = "+X";
E3.chaninfo.topoplot = { 'conv' "on" 'gridscale' 32 };
E3 = pop_saveset(E3, 'filename', 'S03.set', 'filepath', folder, 'savemode', 'onefile', 'version', '6');
s = load('-mat', fullfile(folder, 'S03.set'));
s = rmfield(s, intersect(fieldnames(s), { 'reject' 'stats' 'etc' 'dipfit' 'urchanlocs' 'urevent' 'epoch' })); % smaller file
save(fullfile(folder, 'S04.set'), '-v7.3', '-mat', '-struct', 's');
std_topo(E3, 1, 'recompute', 'on');
std_topo(pop_loadset('filename', 'S04.set', 'filepath', folder), 1, 'recompute', 'on');

rewrite([sub '.daterp'], [sub '.daterp'], '-v6');
rewrite([sub '.daterp'], fullfile(folder, 'sub_v73.daterp'), '-v7.3');
rewrite([sub '.datspec'], [sub '.datspec'], '-v6');
rewrite(fullfile(folder, 'S02.icatopo'), fullfile(folder, 'S02.icatopo'), '-v7.3');

function rewrite(filein, fileout, version)
s = load('-mat', filein);
for f = { 'datafile' 'datafiles' } % names without the folder of this computer
  if isfield(s, f{1})
    [~, names, exts] = cellfun(@fileparts, cellstr(s.(f{1})), 'uniformoutput', false);
    s.(f{1}) = strcat(names, exts);
  end
end
save(fileout, version, '-mat', '-struct', 's');
