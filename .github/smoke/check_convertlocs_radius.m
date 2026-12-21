chans = convertlocs(EEG.chanlocs, 'topo2all');
assert(isequal([chans.sph_radius], 85*ones(1, EEG.nbchan)) && ~any(isnan([chans.X chans.Y chans.Z])));
