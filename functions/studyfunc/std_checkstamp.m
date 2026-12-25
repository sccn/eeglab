% STD_CHECKSTAMP - Validate a STUDY measure file against current datasets and options.
%
% Usage:
%   >> [ok, msg, hasStamp] = std_checkstamp(filename, EEG);
%   >> [ok, msg, hasStamp] = std_checkstamp(filename, EEG, rows, opts);
%
% Inputs:
%   filename - path to the STUDY measure file on disk.
%   EEG      - EEG dataset struct or struct array expected for this file.
%   rows     - (optional) requested channel labels (cell) or component
%              indices (numeric vector). Must be a subset of stored rows.
%   opts     - (optional) measure options struct or cell (see STD_DATASTAMP).
%              When rows and opts are omitted, only the datasets are checked.
%
% Outputs:
%   ok       - true if the measure file is valid and can be reused.
%   msg      - empty when ok is true, otherwise the name of the first
%              datastamp line (or legacy 'datafiles') that differs.
%   hasStamp - true when the file contains a 'datastamp' variable, false
%              for older unstamped measure files.
%
% See also: STD_DATASTAMP, STD_DATASUM, STD_PRECOMP, STD_READDATA

% Copyright (C) 2026 Arnaud Delorme, SCCN, INC, UCSD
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

function [ok, msg, hasStamp] = std_checkstamp(filename, EEG, rows, opts)

persistent cacheKeys cacheVals;
if isempty(cacheKeys)
  cacheKeys = {};
  cacheVals = {};
end

ok = false;
msg = '';
hasStamp = false;

if nargin < 2
  help std_checkstamp;
  return;
end
if ~exist(filename, 'file')
  msg = 'file';
  return;
end

warnState = warning;
warning('off');
try
  S = load('-mat', filename, 'datastamp', 'datafiles', 'datafile');
catch
  warning(warnState);
  msg = 'eeglab-datastamp';
  return;
end
warning(warnState);

% 1. No stamp (older file): compare file names without folders
if ~isfield(S, 'datastamp')
  hasStamp = false;
  if isfield(S, 'datafiles') && ~isempty(S.datafiles)
    storedList = S.datafiles;
  elseif isfield(S, 'datafile') && ~isempty(S.datafile)
    storedList = S.datafile;
  else
    ok = true;
    return;
  end
  if ischar(storedList)
    storedList = {storedList};
  end
  if ~iscell(storedList) || numel(storedList) ~= numel(EEG)
    msg = 'datafiles';
    return;
  end
  for k = 1:numel(EEG)
    if ~ischar(storedList{k})
      msg = 'datafiles';
      return;
    end
    [~, fn1, ext1] = fileparts(strrep(storedList{k}, '\', '/'));
    curFn = '';
    if isfield(EEG(k), 'filename') && ischar(EEG(k).filename)
      curFn = EEG(k).filename;
    end
    [~, fn2, ext2] = fileparts(strrep(curFn, '\', '/'));
    if ~strcmp([fn1 ext1], [fn2 ext2])
      msg = 'datafiles';
      return;
    end
  end
  ok = true;
  return;
end

hasStamp = true;

% 2. Unknown version or unreadable text: not valid, never an error
[parsedOk, keys, vals] = parse_stamp(S.datastamp);
if ~parsedOk
  msg = 'eeglab-datastamp';
  return;
end

% 3. Measure, rows, number of datasets, path and options
[measureFolder, ~, ext] = fileparts(filename);
if ~isempty(ext) && ext(1) == '.'
  expectedMeasure = lower(ext(2:end));
else
  expectedMeasure = lower(ext);
end

[foundMeasure, storedMeasure] = lookup_line(keys, vals, 'measure');
if ~foundMeasure || ~strcmp(storedMeasure, expectedMeasure)
  msg = 'measure';
  return;
end

if nargin >= 3
  [foundRows, storedRows] = lookup_line(keys, vals, 'rows');
  reqRowsEnc = std_datastamp('-rows', rows);
  if ~foundRows || any(storedRows == '?') || any(reqRowsEnc == '?')
    msg = 'rows';
    return;
  end
  if ~isempty(reqRowsEnc)
    storedTokens = split_comma(storedRows);
    reqTokens = split_comma(reqRowsEnc);
    if iscell(rows)
      if ~all(ismember(lower(reqTokens), lower(storedTokens)))
        msg = 'rows';
        return;
      end
    else
      if ~all(ismember(reqTokens, storedTokens))
        msg = 'rows';
        return;
      end
    end
  end
end

nset = numel(EEG);
[foundNset, storedNset] = lookup_line(keys, vals, 'datasets');
if ~foundNset || ~strcmp(storedNset, sprintf('%.0f', nset))
  msg = 'datasets';
  return;
end

infos = cell(1, nset);
for k = 1:nset
  infos{k} = std_datastamp('-setinfo', measureFolder, EEG(k));
  pkey = sprintf('set%.0f.path', k);
  [foundPath, storedPath] = lookup_line(keys, vals, pkey);
  if ~foundPath || ~strcmp(storedPath, infos{k}.path)
    msg = pkey;
    return;
  end
end

% Collect stored opt.* lines
optMask = strncmp(keys, 'opt.', 4);
storedOptKeys = keys(optMask);
storedOptVals = vals(optMask);

if nargin >= 4
  [expOptNames, expOptVals] = std_datastamp('-options', expectedMeasure, EEG, opts);
  nExp = numel(expOptNames);
  nSto = numel(storedOptKeys);
  nMin = min(nExp, nSto);
  for i = 1:nMin
    expKey = ['opt.' expOptNames{i}];
    if ~strcmp(storedOptKeys{i}, expKey)
      if strcmp(storedOptKeys{i}, sort_first(storedOptKeys{i}, expKey))
        msg = storedOptKeys{i};
      else
        msg = expKey;
      end
      return;
    end
    if any(storedOptVals{i} == '?') || any(expOptVals{i} == '?') || ~strcmp(storedOptVals{i}, expOptVals{i})
      msg = expKey;
      return;
    end
  end
  if nExp ~= nSto
    if nExp > nSto
      msg = ['opt.' expOptNames{nMin + 1}];
    else
      msg = storedOptKeys{nMin + 1};
    end
    return;
  end
end

% 4. Compare only what the measure uses
isTopo = strcmp(expectedMeasure, 'icatopo');
isComp = strncmp(expectedMeasure, 'ica', 3) && ~isTopo;
isChan = strncmp(expectedMeasure, 'dat', 3);

[~, storedRmcomps] = lookup_line(keys, vals, 'opt.rmcomps');
[~, storedInterp] = lookup_line(keys, vals, 'opt.interp');
hasRmcomps = ~isempty(storedRmcomps);
hasInterp = ~isempty(storedInterp);

checkDimsLabelsEvents = ~isTopo;
checkIca = isComp || isTopo || (isChan && hasRmcomps);
checkRejected = isChan && hasRmcomps;
checkLocs = isTopo || hasInterp;

for k = 1:nset
  p = sprintf('set%.0f.', k);
  info = infos{k};
  if checkDimsLabelsEvents
    if ~line_equals(keys, vals, [p 'dims'], info.dims), msg = [p 'dims']; return; end
    if ~line_equals(keys, vals, [p 'labels'], info.labels), msg = [p 'labels']; return; end
  end
  if checkLocs
    if ~line_equals(keys, vals, [p 'locs'], info.locs), msg = [p 'locs']; return; end
  end
  if checkDimsLabelsEvents
    if ~line_equals(keys, vals, [p 'events'], info.events), msg = [p 'events']; return; end
  end
  if checkIca
    if ~line_equals(keys, vals, [p 'ica'], info.ica), msg = [p 'ica']; return; end
    if ~line_equals(keys, vals, [p 'icachans'], info.icachans), msg = [p 'icachans']; return; end
  end
  if checkRejected
    if ~line_equals(keys, vals, [p 'rejected'], info.rejected), msg = [p 'rejected']; return; end
  end
end

% Topographies skip the data and the file dates
if isTopo
  ok = true;
  return;
end

% 5. Data in memory (EEG.data numeric): sample must be equal
sampleSums = cell(1, nset);
for k = 1:nset
  sampleSums{k} = '-';
  if isfield(EEG(k), 'data') && isnumeric(EEG(k).data)
    skey = sprintf('set%.0f.sample', k);
    sampleSums{k} = std_datastamp('-sample', EEG(k));
    if ~line_equals(keys, vals, skey, sampleSums{k})
      msg = skey;
      return;
    end
  end
end

% 6. Sizes and dates all equal, no date 0: valid (fast path)
needDataCheck = false(1, nset);
for k = 1:nset
  p = sprintf('set%.0f.', k);
  info = infos{k};
  if info.hasZeroDate || ...
      ~line_equals(keys, vals, [p 'setfile'], info.setfile) || ...
      ~line_equals(keys, vals, [p 'datafile'], info.datafile)
    needDataCheck(k) = true;
  end
end
if ~any(needDataCheck)
  ok = true;
  return;
end

% 7 & 8. Otherwise compute data and compare (or warn & keep if data file missing)
for k = find(needDataCheck)
  dkey = sprintf('set%.0f.data', k);
  [foundData, storedData] = lookup_line(keys, vals, dkey);
  if ~foundData
    msg = dkey;
    return;
  end
  info = infos{k};
  useCache = ~info.hasZeroDate;
  if useCache
    ckey = sprintf('%s|%s|%s|%s|%s', info.absKey, info.setfile, info.datafile, info.dims, sampleSums{k});
    hit = find(strcmp(ckey, cacheKeys), 1);
  else
    hit = [];
  end
  if ~isempty(hit)
    curData = cacheVals{hit};
  else
    [curData, missingFile] = std_datastamp('-data', EEG(k));
    if ~isempty(missingFile)
      warning('Data file "%s" not found; keeping measure file "%s".', missingFile, filename);
      continue;
    end
    if useCache
      if numel(cacheKeys) >= 1024
        cacheKeys(1) = [];
        cacheVals(1) = [];
      end
      cacheKeys{end+1} = ckey;
      cacheVals{end+1} = curData;
    end
  end
  if ~strcmp(storedData, curData)
    msg = dkey;
    return;
  end
end

ok = true;

% -------------------------------------------------------------------------
% Stamp parsing helpers
% -------------------------------------------------------------------------
function [ok, keys, vals] = parse_stamp(txt)
ok = false;
keys = {};
vals = {};
if ~ischar(txt) || isempty(txt) || ndims(txt) > 2 || min(size(txt)) > 1
  return;
end
txt = reshape(txt, 1, []);
if any(double(txt) > 126) || any(double(txt) < 32 & double(txt) ~= 10)
  return;
end
idx = find(txt == char(10));
if isempty(idx)
  return;
end
bounds = [0 idx length(txt)+1];
nRaw = numel(bounds) - 1;
lines = {};
for i = 1:nRaw
  seg = txt(bounds(i)+1:bounds(i+1)-1);
  if i == nRaw && isempty(seg)
    continue;
  end
  if isempty(seg)
    return;
  end
  lines{end+1} = seg;
end
if numel(lines) < 4
  return;
end
n = numel(lines);
keys = cell(1, n);
vals = cell(1, n);
for i = 1:n
  eq = find(lines{i} == '=', 1);
  if isempty(eq) || eq == 1
    return;
  end
  keys{i} = lines{i}(1:eq-1);
  vals{i} = lines{i}(eq+1:end);
  if isempty(vals{i}), vals{i} = ''; end % Octave: strcmp of 1x0 and 0x0 text is false
end
if ~strcmp(keys{1}, 'eeglab-datastamp') || ~strcmp(vals{1}, '1')
  return;
end
ok = true;

function [found, val] = lookup_line(keys, vals, target)
hit = find(strcmp(target, keys), 1);
if isempty(hit)
  found = false;
  val = '';
else
  found = true;
  val = vals{hit};
end

function tf = line_equals(keys, vals, target, expected)
[found, val] = lookup_line(keys, vals, target);
tf = found && ~any(val == '?') && ~any(expected == '?') && strcmp(val, expected);

function first = sort_first(a, b)
s = sort({a, b});
first = s{1};

function parts = split_comma(s)
if isempty(s)
  parts = {};
  return;
end
idx = find(s == ',');
bounds = [0 idx length(s)+1];
n = numel(idx) + 1;
parts = cell(1, n);
for i = 1:n
  parts{i} = s(bounds(i)+1:bounds(i+1)-1);
end
