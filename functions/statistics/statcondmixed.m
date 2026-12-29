% STATCONDMIXED - compare a repeated-measures factor across independent
%                 subject groups using a split-plot (mixed) two-way ANOVA
%                 or subject-preserving permutation tests.
% Usage:
%   >> [F, df, pvals, epsilon] = statcondmixed(data, 'key', 'val', ...);
%
% Inputs:
%   data       - K-by-G cell array of numeric arrays, where rows (1..K) are
%                repeated-measures conditions (within subjects), columns
%                (1..G) are independent groups (between subjects), and the
%                last dimension of each array indexes subjects.
%
% Optional inputs:
%   'method'     - ['param'|'parametric'|'perm'|'permutation'|'bootstrap']
%                  statistical method {default: 'param'}. Bootstrap is not
%                  supported for mixed designs and raises an error.
%   'naccu'      - [integer] number of random permutations when 'method' is
%                  'perm' {default: 200}.
%   'subjects'   - [cell array] K-by-G cell array of cell arrays of subject
%                  ID strings matching the subject dimension of each cell in
%                  'data'. When empty, column i in every row of a group is
%                  assumed to correspond to the same subject {default: {}}.
%   'sphericity' - ['assumed'|'gg'] sphericity assumption for parametric
%                  condition and interaction p-values ('gg' applies the
%                  Greenhouse-Geisser adjustment to degrees of freedom)
%                  {default: 'assumed'}.
%   'verbose'    - ['on'|'off'] print summary line {default: 'on'}.
%
% Outputs:
%   F          - 1-by-3 cell array {condition, group, interaction} of F
%                statistics with the feature dimensions of 'data'.
%   df         - 1-by-3 cell array of unscaled [df_num, df_den] pairs:
%                {[K-1, (K-1)*(N-G)], [G-1, N-G], [(G-1)*(K-1), (K-1)*(N-G)]}.
%   pvals      - 1-by-3 cell array {condition, group, interaction} of p-values.
%   epsilon    - Greenhouse-Geisser sphericity factor array with the feature
%                dimensions of 'data'.
%
% Author: Arnaud Delorme, SCCN/INC/UCSD, La Jolla, 2026
%
% See also: STATCOND, STD_STAT

% Copyright (C) Arnaud Delorme
%
% This file is part of EEGLAB, see http://www.eeglab.org
% for the documentation and details.
%
% Redistribution and use in source and binary forms, with or without
% modification, are permitted provided that the following conditions are met:
%
% 1. Redistributions of source code must retain the above copyright notice,
% this list of conditions and the following disclaimer.
%
% 2. Redistributions in binary form must reproduce the above copyright notice,
% this list of conditions and the following disclaimer in the documentation
% and/or other materials provided with the distribution.
%
% THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
% AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
% IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
% ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
% LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
% CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
% SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
% INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
% CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
% ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
% THE POSSIBILITY OF SUCH DAMAGE.

function [F, df, pvals, epsilon] = statcondmixed(data, varargin)

  if nargin < 1
    help statcondmixed;
    return;
  end

  g = parse_inputs(varargin);
  if strcmpi(g.method, 'bootstrap')
    error('statcondmixed:bootstrap', ...
      'Bootstrap is unavailable for mixed designs. Use permutation (''perm'') or parametric (''param'') statistics instead.');
  end

  if ~iscell(data) || ndims(data) ~= 2 || size(data, 1) < 2 || size(data, 2) < 2
    error('statcondmixed: ''data'' must be a K-by-G cell array with K >= 2 and G >= 2.');
  end
  [K, G] = size(data);

  % Determine the subject dimension from the largest ndims across all cells
  % because MATLAB drops trailing singleton dimensions.
  peopleDim = 2;
  firstNonEmpty = [];
  for idx = 1:numel(data)
    if ~isempty(data{idx})
      peopleDim = max(peopleDim, ndims(data{idx}));
      if isempty(firstNonEmpty)
        firstNonEmpty = idx;
      end
    end
  end
  if isempty(firstNonEmpty)
    error('statcondmixed:incomplete', 'Group 1 condition 1 has no subjects.');
  end

  featSize = zeros(1, peopleDim - 1);
  for d = 1:(peopleDim - 1)
    featSize(d) = size(data{firstNonEmpty}, d);
  end
  P = prod(featSize);

  for grpIdx = 1:G
    for c = 1:K
      if isempty(data{c, grpIdx})
        error('statcondmixed:incomplete', ...
          'Incomplete subject profiles in group %d: condition %d has no subjects.', grpIdx, c);
      end
      for d = 1:(peopleDim - 1)
        if size(data{c, grpIdx}, d) ~= featSize(d)
          error('statcondmixed: feature dimensions must match across all cells.');
        end
      end
      if any(isnan(data{c, grpIdx}(:))) || any(isinf(data{c, grpIdx}(:)))
        error('Statcond: One of the input array contains NaNs or Infinite values');
      end
    end
  end

  % Check and match subject profiles across conditions within each group.
  n_g = zeros(1, G);
  order = cell(K, G);
  if ~isempty(g.subjects)
    if ~iscell(g.subjects) || ~isequal(size(g.subjects), [K, G])
      error('statcondmixed:incomplete', ...
        'The ''subjects'' cell array must have the same %d-by-%d size as ''data''.', K, G);
    end
    normIds = cell(K, G);
    groupUniqueIds = cell(1, G);
    for grpIdx = 1:G
      allGrpIds = {};
      for c = 1:K
        n_cg = size(data{c, grpIdx}, peopleDim);
        cellIds = normalize_cellstr(g.subjects{c, grpIdx});
        if numel(cellIds) ~= n_cg
          error('statcondmixed:incomplete', ...
            'Group %d condition %d has %d data column(s) but %d subject ID(s).', ...
            grpIdx, c, n_cg, numel(cellIds));
        end
        normIds{c, grpIdx} = cellIds;
        allGrpIds = [allGrpIds, cellIds]; %#ok<AGROW>
      end
      groupUniqueIds{grpIdx} = unique(allGrpIds);
    end

    for g1 = 1:(G - 1)
      for g2 = (g1 + 1):G
        dup = intersect(groupUniqueIds{g1}, groupUniqueIds{g2});
        if ~isempty(dup)
          error('statcondmixed:ambiguous', ...
            ['Subject ID(s) %s appear in both group %d and group %d. ' ...
             'Set STUDY.design(d).variable(v).pairing = ''on'' for your design d and variable v if that variable varies within subjects.'], ...
            format_ids(dup), g1, g2);
        end
      end
    end

    for grpIdx = 1:G
      keys1 = make_occurrence_keys(normIds{1, grpIdx});
      n_g(grpIdx) = numel(keys1);
      order{1, grpIdx} = 1:n_g(grpIdx);
      for c = 2:K
        keysc = make_occurrence_keys(normIds{c, grpIdx});
        [tf, loc] = ismember(keys1, keysc);
        if numel(keysc) ~= numel(keys1) || ~all(tf)
          badKeys = union(setdiff(keys1, keysc), setdiff(keysc, keys1));
          badIds = unique(cellfun(@extract_raw_id, badKeys, 'UniformOutput', false));
          error('statcondmixed:incomplete', ...
            'Incomplete subject profiles in group %d (condition 1 vs condition %d) for subject ID(s): %s.', ...
            grpIdx, c, format_ids(badIds));
        end
        order{c, grpIdx} = loc;
      end
    end
  else
    for grpIdx = 1:G
      n1 = size(data{1, grpIdx}, peopleDim);
      n_g(grpIdx) = n1;
      order{1, grpIdx} = 1:n1;
      for c = 2:K
        nc = size(data{c, grpIdx}, peopleDim);
        if nc ~= n1
          error('statcondmixed:incomplete', ...
            'Incomplete subject profiles in group %d: condition 1 has %d subject(s) while condition %d has %d.', ...
            grpIdx, n1, c, nc);
        end
        order{c, grpIdx} = 1:n1;
      end
    end
  end

  N = sum(n_g);
  if N <= G
    error('statcondmixed:insufficientSubjects', ...
      'Mixed ANOVA requires more total subjects (%d) than groups (%d).', N, G);
  end

  if g.verb
    fprintf('%d x %d, mixed paired/unpaired data, computing F values\n', K, G);
    fprintf('Using split-plot (mixed) 2-way ANOVA\n');
  end

  % Assemble P-by-N-by-K double matrix with matched subject profiles.
  Y = zeros(P, N, K);
  grp = zeros(1, N);
  grpRanges = cell(1, G);
  offset = 0;
  for grpIdx = 1:G
    ng = n_g(grpIdx);
    cols = (offset + 1):(offset + ng);
    grpRanges{grpIdx} = cols;
    grp(cols) = grpIdx;
    for c = 1:K
      tmp = reshape(double(data{c, grpIdx}), [P, ng]);
      Y(:, cols, c) = tmp(:, order{c, grpIdx});
    end
    offset = offset + ng;
  end

  % Split-plot ANOVA sums of squares.
  m = mean(Y, 3);
  C = bsxfun(@minus, Y, m);

  mBarAll = mean(m, 2);
  mBarGrp = zeros(P, G);
  dGrp    = zeros(P, G, K);
  R       = zeros(P, N, K);
  sseGrp  = zeros(P, 1);

  for grpIdx = 1:G
    cols = grpRanges{grpIdx};
    mg = mean(m(:, cols), 2);
    mBarGrp(:, grpIdx) = mg;
    sseGrp = sseGrp + sum(bsxfun(@minus, m(:, cols), mg).^2, 2);

    dg = mean(C(:, cols, :), 2);
    dGrp(:, grpIdx, :) = dg;
    R(:, cols, :) = bsxfun(@minus, C(:, cols, :), dg);
  end

  invNSum = sum(1 ./ n_g);
  ssCond  = sum(sum(dGrp, 2).^2, 3) / invNSum;
  ssGrp   = K * (bsxfun(@minus, mBarGrp, mBarAll).^2 * n_g(:));
  sseGrp  = max(0, K * sseGrp);

  dBar    = mean(C, 2);
  ssInter = sum(bsxfun(@minus, dGrp, dBar).^2, 3) * n_g(:);
  sseCond = max(0, sum(sum(R.^2, 3), 2));

  df1 = [K - 1, (K - 1) * (N - G)];
  df2 = [G - 1, N - G];
  df3 = [(G - 1) * (K - 1), (K - 1) * (N - G)];
  df  = {df1, df2, df3};

  F1 = (ssCond  / df1(1)) ./ (sseCond / df1(2));
  F2 = (ssGrp   / df2(1)) ./ (sseGrp  / df2(2));
  F3 = (ssInter / df3(1)) ./ (sseCond / df3(2));

  % An effect and an error that are both within rounding of zero give 0/0.
  tol = N * K * (N * eps * max(max(abs(Y), [], 3), [], 2)).^2;
  F1(ssCond  <= tol & sseCond <= tol) = NaN;
  F2(ssGrp   <= tol & sseGrp  <= tol) = NaN;
  F3(ssInter <= tol & sseCond <= tol) = NaN;

  % Greenhouse-Geisser sphericity factor per feature.
  needEps = (nargout > 3) || strcmpi(g.sphericity, 'gg');
  if needEps
    if K == 2
      epsVec = ones(P, 1);
    else
      normS2 = zeros(P, 1);
      for k1 = 1:K
        Rk1 = R(:, :, k1);
        normS2 = normS2 + sum(Rk1.^2, 2).^2;
        for k2 = (k1 + 1):K
          normS2 = normS2 + 2 * sum(Rk1 .* R(:, :, k2), 2).^2;
        end
      end
      epsVec = ones(P, 1);
      pos = normS2 > 0;
      epsVec(pos) = (sseCond(pos).^2) ./ ((K - 1) * normS2(pos));
      epsVec(pos) = min(1, max(1 / (K - 1), epsVec(pos)));
    end
  end

  if strcmpi(g.method, 'param')
    p2 = myfpval(F2, df2(1), df2(2));
    if strcmpi(g.sphericity, 'gg')
      p1 = zeros(P, 1);
      p3 = zeros(P, 1);
      for p = 1:P
        ep = epsVec(p);
        p1(p) = myfpval(F1(p), df1(1) * ep, df1(2) * ep);
        p3(p) = myfpval(F3(p), df3(1) * ep, df3(2) * ep);
      end
    else
      p1 = myfpval(F1, df1(1), df1(2));
      p3 = myfpval(F3, df3(1), df3(2));
    end
  else
    % Subject-preserving permutation tests working from group sums.
    B = g.naccu;
    thr1 = F1 * (1 - 1e-10);
    thr2 = F2 * (1 - 1e-10);
    thr3 = F3 * (1 - 1e-10);

    % Precompute group-test quantities.
    m0 = bsxfun(@minus, m, mean(m, 2));
    sstM = sum(m0.^2, 2);

    % Precompute interaction-test quantities.
    C0 = bsxfun(@minus, C, dBar);
    sstC = sum(sum(C0.^2, 3), 2);
    C0Mat = reshape(permute(C0, [1 3 2]), [P * K, N]);

    % Precompute reduced-model residuals E for condition permutations.
    sumD = sum(dGrp, 2);
    E = zeros(P, N, K);
    for grpIdx = 1:G
      cols = grpRanges{grpIdx};
      dTildeG = dGrp(:, grpIdx, :) - (1 / (n_g(grpIdx) * invNSum)) * sumD;
      E(:, cols, :) = bsxfun(@minus, C(:, cols, :), dTildeG);
    end
    sstE = sum(sum(E.^2, 3), 2);
    EMat = reshape(E, [P, N * K]);

    invSqrtN = 1 ./ sqrt(n_g);
    invSqrtN4 = reshape(invSqrtN, [1, G, 1, 1]);
    invSqrtNSubj = invSqrtN(grp);
    subjIdx = 1:N;

    count1 = zeros(P, 1);
    count2 = zeros(P, 1);
    count3 = zeros(P, 1);

    chunkMax = max(1, min(64, floor(8e6 / max(1, P * K * G))));
    done = 0;
    while done < B
      chunk = min(chunkMax, B - done);

      % Group and interaction draws: permute group labels across subjects.
      Hg = zeros(N, G * chunk);
      Hi = zeros(N, G * chunk);
      for j = 1:chunk
        pg = randperm(N);
        pi = randperm(N);
        baseCol = (j - 1) * G;
        for grpIdx = 1:G
          w = invSqrtN(grpIdx);
          Hg(pg(grpRanges{grpIdx}), baseCol + grpIdx) = w;
          Hi(pi(grpRanges{grpIdx}), baseCol + grpIdx) = w;
        end
      end

      Sg = m0 * Hg;
      bg = reshape(sum(reshape(Sg.^2, [P, G, chunk]), 2), [P, chunk]);
      eg = max(0, bsxfun(@minus, sstM, bg));
      F2s = (bg / df2(1)) ./ (eg / df2(2));
      count2 = count2 + sum(bsxfun(@ge, F2s, thr2), 2);

      Ti = C0Mat * Hi;
      bi = reshape(sum(sum(reshape(Ti.^2, [P, K, G, chunk]), 3), 2), [P, chunk]);
      ei = max(0, bsxfun(@minus, sstC, bi));
      F3s = (bi / df3(1)) ./ (ei / df3(2));
      count3 = count3 + sum(bsxfun(@ge, F3s, thr3), 2);

      % Condition draws: permute the K residuals within each subject.
      Wc = zeros(N * K, G * K * chunk);
      for j = 1:chunk
        [~, permK] = sort(rand(K, N), 1);
        baseCol = (j - 1) * G * K;
        for kNew = 1:K
          rows = subjIdx + (permK(kNew, :) - 1) * N;
          cols = baseCol + (kNew - 1) * G + grp;
          Wc(rows + (cols - 1) * (N * K)) = invSqrtNSubj;
        end
      end

      Vc = reshape(EMat * Wc, [P, G, K, chunk]);
      ec = max(0, bsxfun(@minus, sstE, reshape(sum(sum(Vc.^2, 3), 2), [P, chunk])));
      sumMeans = sum(bsxfun(@times, Vc, invSqrtN4), 2);
      bc = reshape(sum(sumMeans.^2, 3), [P, chunk]) / invNSum;
      F1s = (bc / df1(1)) ./ (ec / df1(2));
      count1 = count1 + sum(bsxfun(@ge, F1s, thr1), 2);

      done = done + chunk;
    end

    p1 = (1 + count1) / (B + 1);
    p2 = (1 + count2) / (B + 1);
    p3 = (1 + count3) / (B + 1);
    p1(isnan(F1)) = NaN;
    p2(isnan(F2)) = NaN;
    p3(isnan(F3)) = NaN;
  end

  outSize = featSize;
  if numel(outSize) == 1
    outSize = [outSize, 1];
  end
  F = {reshape(F1, outSize), reshape(F2, outSize), reshape(F3, outSize)};
  pvals = {reshape(p1, outSize), reshape(p2, outSize), reshape(p3, outSize)};
  if needEps
    epsilon = reshape(epsVec, outSize);
  end
end

function g = parse_inputs(args)
  if mod(numel(args), 2) ~= 0
    error('statcondmixed: optional arguments must be ''key'', value pairs.');
  end
  g.naccu = 200;
  g.method = 'param';
  g.subjects = {};
  g.sphericity = 'assumed';
  g.verbose = 'on';

  for i = 1:2:numel(args)
    key = args{i};
    val = args{i + 1};
    if exist('isstring', 'builtin') && isstring(key)
      key = char(key);
    end
    if ~ischar(key)
      error('statcondmixed: parameter names must be strings.');
    end
    switch lower(key)
      case {'method', 'mode'}
        if exist('isstring', 'builtin') && isstring(val), val = char(val); end
        if ~ischar(val) || ~any(strcmpi(val, {'param', 'parametric', 'perm', 'permutation', 'bootstrap'}))
          error('statcondmixed: wrong value for argument ''method''.');
        end
        g.method = lower(val);
      case 'naccu'
        if ~isempty(val)
          if ~isnumeric(val) || ~isscalar(val) || isnan(val) || isinf(val) || round(val) < 1
            error('statcondmixed: ''naccu'' must be a positive integer.');
          end
          g.naccu = round(double(val));
        end
      case 'subjects'
        if isempty(val)
          g.subjects = {};
        elseif iscell(val)
          g.subjects = val;
        else
          error('statcondmixed: ''subjects'' must be a cell array.');
        end
      case 'sphericity'
        if exist('isstring', 'builtin') && isstring(val), val = char(val); end
        if ~ischar(val) || ~any(strcmpi(val, {'assumed', 'gg'}))
          error('statcondmixed: ''sphericity'' must be ''assumed'' or ''gg''.');
        end
        g.sphericity = lower(val);
      case 'verbose'
        if exist('isstring', 'builtin') && isstring(val), val = char(val); end
        if ~ischar(val) || ~any(strcmpi(val, {'on', 'off'}))
          error('statcondmixed: ''verbose'' must be ''on'' or ''off''.');
        end
        g.verbose = lower(val);
      otherwise
        error('statcondmixed: unknown parameter ''%s''.', key);
    end
  end

  if strcmpi(g.method, 'parametric')
    g.method = 'param';
  elseif strcmpi(g.method, 'permutation')
    g.method = 'perm';
  end
  g.verb = strcmpi(g.verbose, 'on');
end

function out = normalize_cellstr(in)
  if exist('isstring', 'builtin') && isstring(in)
    in = cellstr(in);
  end
  if ~iscell(in)
    error('statcondmixed:incomplete', 'Each element of ''subjects'' must be a cell array of subject ID strings.');
  end
  out = cell(1, numel(in));
  for i = 1:numel(in)
    v = in{i};
    if exist('isstring', 'builtin') && isstring(v) && isscalar(v)
      v = char(v);
    end
    if ~ischar(v)
      error('statcondmixed:incomplete', 'Subject IDs must be character strings.');
    end
    out{i} = reshape(v, 1, []);
  end
end

function keys = make_occurrence_keys(cellIds)
  n = numel(cellIds);
  keys = cell(1, n);
  for i = 1:n
    occ = sum(strcmp(cellIds(1:i), cellIds{i}));
    keys{i} = sprintf('%s\n%d', cellIds{i}, occ);
  end
end

function raw = extract_raw_id(key)
  nl = find(key == sprintf('\n'), 1, 'last');
  if isempty(nl)
    raw = key;
  else
    raw = key(1:(nl - 1));
  end
end

function str = format_ids(ids)
  if isempty(ids)
    str = '(none)';
    return;
  end
  parts = cell(1, numel(ids));
  for i = 1:numel(ids)
    if i < numel(ids)
      parts{i} = [ids{i}, ', '];
    else
      parts{i} = ids{i};
    end
  end
  str = [parts{:}];
end
