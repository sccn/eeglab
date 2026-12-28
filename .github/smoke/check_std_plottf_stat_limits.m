% Statistical panels keep their own color scale whatever the data limits are.
if ~exist('OCTAVE_VERSION', 'builtin')
  times = (-8:23)*10;
  freqs = 2:2:16;
  p = ones(8, 32); p(2:6,10:20) = .1; p(4,15) = .01;
  mask = double(p < 0.05);
  dataLimits = {[], [-5 5], [15 38]};
  effects = {'main', 'marginal'};
  for ng = [3 1]
    data = repmat({repmat(sin((1:32)/5), 8, 1, 12)}, 2, ng);
    titles = repmat({'Stat'}, 3, ng+1);
    titles(1:2,1:ng) = {'Data'};
    for e = 1:2
      for masked = 0:1
        if masked, stat = mask; shown = mask; statLimits = [-1 1]; threshold = 0.05;
        else       stat = p; shown = -log10(p); statLimits = [-3 3]; threshold = NaN;
        end
        args = {'freqscale', 'linear', 'effect', effects{e}, 'titles', titles, ...
          'threshold', threshold, 'condstats', repmat({stat}, 1, ng)};
        nStat = 1;
        if ng > 1
          args = [args {'groupstats', {stat stat}, 'interstats', {stat stat stat}}];
          if e == 1, nStat = 3; else nStat = 5; end
        end
        for k = 1:numel(dataLimits)
          limits = dataLimits{k};
          if isempty(limits)
            std_plottf(times, freqs, data, args{:});
            limits = [-1 1]*max(abs(data{1}(:)));
          else
            std_plottf(times, freqs, data, args{:}, 'caxis', limits);
          end
          ax = findall(gcf, 'type', 'axes');
          names = arrayfun(@(x) get(get(x, 'title'), 'string'), ax, 'UniformOutput', false);
          statAxes = ax(strcmp(names, 'Stat'));
          dataAxes = ax(strcmp(names, 'Data'));
          assert(numel(statAxes) == nStat && numel(dataAxes) == 2*ng);
          for a = statAxes'
            assert(isequal(get(a, 'clim'), statLimits));
            assert(max(max(abs(get(findall(a, 'type', 'image'), 'cdata') - shown))) < 1e-12);
          end
          for a = dataAxes'
            assert(max(abs(get(a, 'clim') - limits)) < 1e-12);
          end
          close(gcf);
        end
      end
    end
  end
end
