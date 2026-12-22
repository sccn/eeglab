EEGnoloc = EEG;
for f = {'theta','radius','X','Y','Z','sph_theta','sph_phi','sph_radius'}
  EEGnoloc.chanlocs(2).(f{1}) = [];
end
lastwarn('');
EEGalone = eeg_interp(EEGnoloc, 2);
assert(~isempty(strfind(lastwarn, 'EOG1')));
assert(EEGalone.nbchan == 32 && size(EEGalone.data, 1) == 32 && length(EEGalone.chanlocs) == 32);
assert(isequal(EEGalone.data, EEGnoloc.data));
% Request two located channels because one alone fails in Octave (#1066).
EEGtwo = eeg_interp(EEGnoloc, [3 10]);
EEGmixed = eeg_interp(EEGnoloc, [3 10 2]);
assert(isequal(EEGmixed.data(2,:), EEGnoloc.data(2,:)));
assert(isequal(EEGmixed.data, EEGtwo.data));
assert(~isequal(EEGmixed.data(3,:), EEGnoloc.data(3,:)));
