if exist('OCTAVE_VERSION', 'builtin') || ~exist('sopen', 'file')
  fprintf('Skipping mapped import check (requires MATLAB and BIOSIG).\n');
  return;
end

for ext = {'edf', 'bdf'}
  file = fullfile('sample_data', 'test_data', ['test.' ext{1}]);
  for options = {{}, {'blockrange', [0 30]}, {'blockrange', [3 47]}}
    args = options{1};
    A = pop_biosig(file, 'memorymapped', 'off', args{:});
    B = pop_biosig(file, 'memorymapped', 'on', args{:});
    assert(isequal(size(A.data), size(B.data)));
    assert(isequaln(A.data(:,:), B.data(:,:)));
    assert(isequaln(A.event, B.event));
    assert(isequaln(A.urevent, B.urevent));
    if isempty(args)
      assert(isequal(size(A.data), [16 15360]));
      if strcmp(ext{1}, 'edf')
        assert(isempty(A.event));
      else
        assert(numel(A.event) == 41);
      end
    end
  end
end
fprintf('Mapped import check passed.\n');
