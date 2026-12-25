% Compare saved STUDY spectra with direct estimates for one and two datasets.
if ~exist('OCTAVE_VERSION', 'builtin') && license('checkout', 'Signal_Toolbox') && exist('pmtm', 'file') && exist('pburg', 'file')
  folder = tempname;
  mkdir(folder);
  cleanup = onCleanup(@() rmdir(folder, 's'));
  ALLEEG = pop_saveset(pop_select(EEGep, 'trial', 1:3), 'filename', 'S01_a.set', 'filepath', folder);
  ALLEEG(2) = pop_saveset(pop_select(EEGep, 'trial', 4:6), 'filename', 'S01_b.set', 'filepath', folder);
  ALLEEG(3) = pop_saveset(pop_select(EEGep, 'trial', 7:9), 'filename', 'S02_a.set', 'filepath', folder);
  [STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'multiset', 'updatedat', 'off', ...
    'commands', {{'index' 1 'subject' 'S01' 'condition' 'a'} {'index' 2 'subject' 'S01' 'condition' 'b'} ...
    {'index' 3 'subject' 'S02' 'condition' 'a'}});
  STUDY.filepath = folder;

  subjects = {'S01', 'S02'};
  trials = {cat(3, ALLEEG(1).data, ALLEEG(2).data), ALLEEG(3).data};
  modes = {'pmtm', 'pburg'};
  for k = 1:length(modes)
    STUDY.cache = [];
    STUDY = std_precomp(STUDY, ALLEEG, {}, 'spec', 'on', 'recompute', 'on', ...
      'specparams', {'specmode', modes{k}});
    for s = 1:length(subjects)
      spec = load('-mat', fullfile(folder, [subjects{s} '.datspec']));
      data = trials{s};
      for c = [1 size(data, 1)]
        power = spec.(sprintf('chan%d', c));
        assert(isequal(size(power), [numel(spec.freqs) size(data, 3)]));
        for t = 1:size(data, 3)
          if strcmp(modes{k}, 'pmtm')
            [ref, f] = pmtm(data(c,:,t), 4, [], ALLEEG(1).srate);
          else
            [ref, f] = pburg(data(c,:,t), 20, [], ALLEEG(1).srate);
          end
          got = power(:,t);
          ref = cast(ref(:), class(got));
          assert(isequal(spec.freqs(:), f(:)));
          assert(max(abs(got - ref) ./ abs(ref)) < 1e-6);
        end
      end
    end
  end
end
