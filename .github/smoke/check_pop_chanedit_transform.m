ref = pop_chanedit(EEG.chanlocs, 'transform', 'theta = theta + 10');
c = EEG.chanlocs;
loc = [1:4 6:32];
for f = {'theta','radius','X','Y','Z','sph_theta','sph_phi','sph_radius'}
  c(5).(f{1}) = [];
end
out = pop_chanedit(c, 'transform', 'theta = theta + 10');
assert(isempty(out(5).theta) && isempty(out(5).X) && max(abs([out(loc).theta] - [ref(loc).theta])) < 1e-9 && max(abs([out(loc).X out(loc).Y out(loc).Z] - [ref(loc).X ref(loc).Y ref(loc).Z])) < 1e-9);
c = EEG.chanlocs;
c(5).X = [];
c(5).Y = [];
c(5).Z = [];
out = pop_chanedit(c, 'transform', 'theta = theta + 10');
assert(max(abs([out.theta] - [ref.theta])) < 1e-9 && max(abs([out.X out.Y out.Z] - [ref.X ref.Y ref.Z])) < 1e-9);
