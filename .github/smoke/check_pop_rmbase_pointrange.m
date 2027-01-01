% Only requested points inside the recording or epoch contribute to the baseline.
1; % Keep this a script in Octave and define the helper before calling it.

function check_points(E)
  N = E.pnts;
  cases = {0:10,            1:10;
           -5:10,           1:10;
           (N-10):(N+1),    (N-10):N;
           (N-10):(N+2),    (N-10):N;
           [0 2 4 6],       [2 4 6];
           [6 0 2 2 N+1 4], [6 2 2 4]};
  for iCase = 1:size(cases, 1)
    [out, com] = pop_rmbase(E, [], cases{iCase, 1});
    [ref, refcom] = pop_rmbase(E, [], cases{iCase, 2});
    assert(isequal(out.data, ref.data));
    assert(strcmp(com, refcom));
  end

  for points = {-3:0, (N+1):(N+4)}
    message = '';
    try
      pop_rmbase(E, [], points{1});
    catch err
      message = err.message;
    end
    assert(strcmp(message, 'pop_rmbase(): pointrange does not overlap the data'));
  end

  whole = pop_rmbase(E, [], []);
  ref = pop_rmbase(E, [], 1:N);
  assert(isequal(whole.data, ref.data));
  [timed, com] = pop_rmbase(E, [0 100], -3:0);
  [ref, refcom] = pop_rmbase(E, [0 100]);
  assert(isequal(timed.data, ref.data));
  assert(strcmp(com, refcom));

  [out, com] = pop_rmbase(E, [], -5:10, [1 3]);
  ref = pop_rmbase(E, [], 1:10);
  assert(isequal(out.data([1 3], :, :), ref.data([1 3], :, :)));
  EEG = E;
  eval(com);
  assert(isequal(EEG.data, out.data));
  other = setdiff(1:E.nbchan, [1 3]);
  assert(isequal(out.data(other, :, :), E.data(other, :, :)));
end

check_points(EEG);
check_points(EEGep);
