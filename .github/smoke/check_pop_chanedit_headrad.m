% First five electrodes and three fiducials from egi-gsn-hydrocell-32.sfp.
file = [tempname '.sfp'];
fid = fopen(file, 'w');
assert(fid ~= -1);
cleanup = onCleanup(@() delete(file));
fprintf(fid, 'FidNz\t0\t9.071585155\t-2.359754454\n');
fprintf(fid, 'FidT9\t-6.711765\t0.040402876\t-3.251600355\n');
fprintf(fid, 'FidT10\t6.711765\t0.040402876\t-3.251600355\n');
fprintf(fid, 'E1\t-2.695405558\t8.884820317\t1.088308144\n');
fprintf(fid, 'E2\t2.695405558\t8.884820317\t1.088308144\n');
fprintf(fid, 'E3\t-4.459387187\t6.021159964\t4.365321482\n');
fprintf(fid, 'E4\t4.459387187\t6.021159964\t4.365321482\n');
fprintf(fid, 'E5\t-5.47913021\t0.284948655\t6.38332782\n');
fclose(fid);
[c, info] = pop_chanedit([], 'load', file);
points = info.nodatchans;
assert(numel(c) == 5 && numel(points) == 3);
factor = 85 / mean([c.sph_radius points.sph_radius]);

[c2, info2] = pop_chanedit(c, info, 'headrad', 85);
[c3, info3] = pop_chanedit([], 'load', file, 'headrad', 85);
E = pop_select(EEG, 'channel', 1:5);
E.chanlocs = c;
E.chaninfo = info;
E = eeg_checkset(E);
E = pop_chanedit(E, 'headrad', 85);
assert(E.nbchan == 5);
for result = {info2, info3, E.chaninfo}
  scaled = result{1}.nodatchans;
  assert(isequal({scaled.labels}, {points.labels}));
  for field = {'sph_radius', 'X', 'Y', 'Z'}
    assert(max(abs([scaled.(field{1})] - factor * [points.(field{1})])) < 1e-9);
  end
end
for result = {c2, c3, E.chanlocs}
  assert(isequal({result{1}.labels}, {c.labels}));
  assert(max(abs([result{1}.sph_radius] - factor * [c.sph_radius])) < 1e-9);
end
clear cleanup

out = pop_chanedit(EEG, 'headrad', '85');
assert(isequal([out.chanlocs.sph_radius], 85 * ones(1, EEG.nbchan)));

c = EEG.chanlocs;
out = pop_chanedit(c, 'headrad', 90);
assert(abs(mean([out.sph_radius]) - 90) < 1e-9);
polar = rmfield(c, setdiff(fieldnames(c), {'labels', 'theta', 'radius'}));
out = pop_chanedit(polar, 'headrad', 80);
assert(numel([out.X]) == numel(c) && all(abs([out.sph_radius] - 80) < 1e-9));
fields = {'theta', 'radius', 'X', 'Y', 'Z', 'sph_theta', 'sph_phi', 'sph_radius'};
for field = fields
  c(5).(field{1}) = [];
end
out = pop_chanedit(c, 'headrad', 90);
for field = fields
  assert(isempty(out(5).(field{1})));
end
