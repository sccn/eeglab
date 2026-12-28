% Surrogate statistics must not depend on the number of blocks of draws.
% Two copies of the statistics folder: one block, and many blocks.
root = tempname;
folders = {fullfile(root, 'one'), fullfile(root, 'many')};
limits = {'Inf', '2000'};
oldPath = path;
mkdir(root);
cleanupDir = onCleanup(@() rmdir(root, 's'));
cleanupPath = onCleanup(@() path(oldPath));
isOctave = exist('OCTAVE_VERSION', 'builtin') > 0;
if ~isOctave
  savedRng = rng;
  cleanupRng = onCleanup(@() rng(savedRng));
end
for v = 1:2
  copyfile(fullfile('functions', 'statistics'), folders{v});
  source = fileread(fullfile(folders{v}, 'statcond.m'));
  changed = regexprep(source, 'maxBlockBytes = [^;]*;', ['maxBlockBytes = ' limits{v} ';']);
  assert(~isequal(source, changed), 'maxBlockBytes not found in statcond.m');
  fid = fopen(fullfile(folders{v}, 'statcond.m'), 'w');
  fwrite(fid, changed);
  fclose(fid);
end

% test, number of cases per cell, number of draws
tests = {
  't',      [8 8],             'on',  23
  't',      [8 11],            'off', 23
  'anova1', [8 8 8],           'on',  23
  'anova1', [8 11 9],          'off', 23
  'anova2', [8 8 8; 8 8 8],    'on',  23
  'anova2', [8 8 8; 8 8 8],    'off', 23
  't',      [8 8],             'on',  1
};
points = {[1 1], [5 1], [3 4]}; % channels x time points
methods = {'perm', 'bootstrap'};

for iTest = 1:size(tests, 1)
  [name, ncases, paired, naccu] = tests{iTest, :};
  for iPoint = 1:length(points)
    nd = points{iPoint};
    if naccu == 1 && prod(nd) > 1, continue; end % one draw only works for one point
    last = cumsum(ncases(:));
    data = cell(size(ncases));
    for c = 1:numel(ncases)
      trials = last(c)-ncases(c)+1:last(c);
      data{c} = double(EEGep.data(1:nd(1), 100+(1:nd(2)), trials));
      if nd(2) == 1, data{c} = reshape(data{c}, nd(1), ncases(c)); end
    end
    for iMethod = 1:2
      label = sprintf('%s, paired %s, %s, %d x %d points, %d draws', ...
        name, paired, methods{iMethod}, nd, naccu);
      opt = {'method', methods{iMethod}, 'paired', paired, 'naccu', naccu, ...
        'structoutput', 'on', 'verbose', 'on'};
      if ~strcmp(name, 'anova2') && naccu > 1, opt = [opt {'alpha', .05}]; end %#ok<AGROW>
      res = cell(1, 2);
      next = cell(1, 2);
      for v = 1:2
        path(oldPath);
        addpath(folders{v});
        assert(~isempty(strfind(which('statcond'), folders{v})), 'Wrong statcond on the path');
        if isOctave, rand('twister', 1); else, rng(1); end
        out = evalc('res{v} = statcond(data, opt{:});');
        next{v} = rand(1, 3); % state of the generator after the call
        assert(isempty(strfind(out, 'Fast computation failed')), 'Slow method used: %s', label);
      end
      assert(isequal(next{1}, next{2}), 'Random generator state differs: %s', label);
      fields = {'stat', 'df', 'pval', 'surrog'};
      if isfield(res{1}, 'ci'), fields{end+1} = 'ci'; end %#ok<AGROW>
      for f = 1:length(fields)
        a = res{1}.(fields{f});
        b = res{2}.(fields{f});
        assert(isequaln(a, b) && isequal(size(a), size(b)), '%s differs: %s', fields{f}, label);
        if ~iscell(a), a = {a}; b = {b}; end
        assert(isequal(cellfun(@class, a, 'UniformOutput', false), ...
          cellfun(@class, b, 'UniformOutput', false)), 'Class of %s differs: %s', fields{f}, label);
      end
    end
  end
end
path(oldPath);
