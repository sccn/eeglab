% STD_DATASTAMP - Build portable ASCII stamp text for a STUDY measure file.
%
% Usage:
%   >> datastamp = std_datastamp(filename, EEG, rows, opts);
%
% Inputs:
%   filename - path to the target STUDY measure file (.daterp, .icaerp,
%              .datspec, .icaspec, .dattimef, .icatimef, .daterpim,
%              .icaerpim, or .icatopo).
%   EEG      - EEG dataset struct or struct array contributing to the file.
%   rows     - cell array of channel labels or numeric vector of component
%              indices stored in the file.
%   opts     - struct of measure options, {struct, extraKeyValCell}, or
%              {'key', val, ...} cell array (omitted or empty for topographies).
%
% Output:
%   datastamp - 1 x N ASCII char row stored as variable 'datastamp' in the
%               measure file.
%
% Format specification (version 1):
%   datastamp is a 1 x N ASCII char row of key=value lines, each terminated
%   by char(10), in this exact order:
%
%     eeglab-datastamp=1
%     measure=daterp
%     rows='Fz,'Cz
%     datasets=1
%     set1.path='S01.set
%     set1.setfile=1234567,1798175427
%     set1.datafile='S01.fdt,3932160,1798175427
%     set1.dims=32,384,80,128,-1
%     set1.labels=<sum>
%     set1.locs=<sum>
%     set1.events=157,<sum>,<sum>
%     set1.ica=<sum>
%     set1.icachans=1,2,3
%     set1.rejected=
%     set1.sample=<sum>
%     set1.data=<sum>
%     opt.interp=
%     opt.rmbase=-200,0
%     opt.rmcomps=
%     opt.savetrials='on
%     opt.trialindices=
%
%   Values:
%   - Number: %.10g in lower case, minus zero written 0. File sizes and
%     dates use %.0f. Logical values are numbers (0 or 1).
%   - Numeric vector (row or column): values joined by ','.
%     Matrix (R > 1 and C > 1): 'RxC:' then values in column order joined by ','.
%   - Anything empty: nothing after '='.
%   - Text: '''' followed by UTF-8 bytes percent-encoded like Python
%     urllib.parse.quote(s, safe='/') (safe ASCII: A-Z a-z 0-9 - . _ ~ /).
%     A MATLAB string scalar ("on") is written as the same text ('on').
%   - Cell: '{a;b}' in column order.
%   - Struct: '<name:value;name:value>' with sorted field names, and struct
%     array elements joined by '|'.
%   - Any other type: '?', which never matches.
%
%   Checksum <sum> (STD_DATASUM):
%   - Written 'nbytes-h1-h2' over bytes padded with one zero byte if nbytes
%     is odd, read as little-endian uint16 words w:
%     h = mod(h*r + w, p) from h = 0, with (p, r) = (67108859, 31415926)
%     for h1 and (67108837, 27182818) for h2.
%
%   Dataset lines (set1..setN):
%   - path: POSIX path of the .set file relative to the measure file folder
%     (using '/' and '..' after making both paths absolute; absolute path
%     with '/' when on different Windows drives), encoded as text.
%   - setfile: '<bytes>,<date>' of the .set file.
%   - datafile: '<encoded_name>,<bytes>,<date>' of the .fdt or .dat file, or
%     empty when the data are stored inside the .set file. This is the file
%     that the .set file on disk names now, even when the dataset was loaded
%     before a later save moved the samples.
%   - Dates are whole UTC seconds rounded down. Date is written 0 ("always
%     check content") when the file is less than 3 seconds old, when
%     EEG.data is numeric and EEG.saved is 'no', or when the numeric
%     EEG.data differ from the data on disk.
%   - dims: 'nbchan,pnts,trials,srate,xmin'.
%   - labels: checksum of the encoded channel labels joined by ','.
%   - locs: checksum of little-endian int32 round(1e4*[X Y Z theta radius]),
%     channels x 5 in column order, missing/non-finite value 0. int32
%     rounding is half away from zero: sign(x)*floor(abs(x)+0.5).
%   - events: '<count>,<latency_sum>,<type_sum>', where latency_sum is the
%     checksum of little-endian float64 round(100*latency) (1-based latency
%     as in .set, half away from zero, minus zero removed) and type_sum is
%     the checksum of event types encoded as values and joined by ','.
%   - ica: '<sum1>,<sum2>'. U = double(icaweights)*double(icasphere) and M is
%     the largest absolute value of each row (1 when it is 0 or not finite).
%     Q = [U./M log(M)]*1e7, with log(M) as a last column. sum1 is the
%     checksum of little-endian int32 round(Q) in column order and sum2 the
%     one of round(Q+0.25), rounded half away from zero as above. Two
%     decompositions are the same when sum1 or sum2 is equal: the rounding
%     noise of a matrix product cannot change both, a real change does.
%   - icachans: icachansind vector. rejected: find(reject.gcompreject).
%   - topoplot (icatopo files only, after icachans): the settings of chaninfo
%     that TOPOPLOT uses, as the cell { lower(nosedir) shrink topoplot }.
%     A missing nosedir is '+x', a missing shrink or topoplot is empty.
%   - data: checksum of all data values as little-endian float32,
%     channels x (points * trials) in column order, after adding 0 to remove
%     minus zero and replacing every NaN with uint32 2143289344 (0x7FC00000).
%   - sample: same float32 checksum on time points 1:s:F (F = pnts*trials,
%     all channels), starting from s = ceil(F / max(1, floor(2^18/nbchan)))
%     and adding 1 until gcd(s, pnts) == 1.
%
%   Rows and Options:
%   - rows: encoded channel labels joined by ',' or component indices.
%   - opt.<name>: sorted by name, defaults filled in:
%     * All except topographies: interp (encoded labels joined by ',', then
%       ',' and the locs checksum; empty when no interp or for components),
%       rmcomps (empty when the option is not given, and always for
%       components; one cell per dataset when it is given, even with nothing
%       to remove, as in '{}' for one dataset and '{;}' for two),
%       savetrials, trialindices (empty when all cells empty or 1:trials).
%     * ERP (daterp, icaerp): rmbase.
%     * Spectrum (datspec, icaspec): burgorder, continuous, epochlim,
%       epochrecur, ft_freqanalysis_opt, ft_method, ft_output, logtrials
%       ('notset' resolved to 'on' for 'fft', else 'off'), nfft, nw, output,
%       specmode, timerange.
%     * ERSP/ITC (dattimef, icatimef): alpha, baseline, cycles, freqs,
%       freqscale, padratio, timelimits.
%     * ERP image (daterpim, icaerpim): concatenate, erpimageopt, nlines,
%       smoothing, sortfield, sorttype, sortwin.
%     * Topographies (icatopo): none.
%     * Pass-through options to spectopo, newtimef or erpimage:
%       opt.x.<lowercase_name> (last value wins), leaving out plot, plotersp,
%       plotitc, plotphase, verbose and title.
%
% See also: STD_CHECKSTAMP, STD_DATASUM, STD_PRECOMP, STD_READDATA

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

function [out1, out2] = std_datastamp(filename, varargin)

if nargin < 1
  help std_datastamp;
  return;
end

% Internal helper dispatch for std_checkstamp and std_readfile
if ischar(filename) && ~isempty(filename) && filename(1) == '-'
  switch filename
    case '-rows'
      out1 = encode_rows(varargin{1});
      return;
    case '-options'
      [out1, out2] = build_options(varargin{1}, varargin{2}, varargin{3});
      return;
    case '-setinfo'
      out1 = build_setinfo(varargin{1}, varargin{2});
      return;
    case '-sample'
      out1 = compute_sample_only(varargin{1});
      return;
    case '-data'
      [out1, out2] = compute_data_only(varargin{1});
      return;
    case '-locate'
      out1 = locate_samples(varargin{1});
      return;
    case '-interp'
      out1 = encode_interp(varargin{1}, false);
      return;
    case '-sameica'
      out1 = same_ica(varargin{1}, varargin{2});
      return;
    case '-relpaths'
      out1 = extract_relpaths(varargin{1});
      return;
  end
end

EEG = varargin{1};
if nargin >= 3, rows = varargin{2}; else rows = []; end
if nargin >= 4, opts = varargin{3}; else opts = struct(); end

[measureFolder, ~, ext] = fileparts(filename);
if ~isempty(ext) && ext(1) == '.'
  measure = lower(ext(2:end));
else
  measure = lower(ext);
end

lines = {};
lines{end+1} = 'eeglab-datastamp=1';
lines{end+1} = ['measure=' measure];
lines{end+1} = ['rows=' encode_rows(rows)];
lines{end+1} = sprintf('datasets=%.0f', numel(EEG));

for k = 1:numel(EEG)
  p = sprintf('set%.0f.', k);
  E = locate_samples(EEG(k)); % a later save may have moved the samples to or from a .fdt file
  info = build_setinfo(measureFolder, E);
  [sampleSum, dataSum] = compute_sample_and_data(E);
  if ~info.hasZeroDate && isnumeric(E.data) && ~strcmp(dataSum, disk_data_sum(E, info))
    E.saved = 'no'; % changed since it was loaded: the dates of the files say nothing of these data
    info = build_setinfo(measureFolder, E);
  end
  lines{end+1} = [p 'path=' info.path];
  lines{end+1} = [p 'setfile=' info.setfile];
  lines{end+1} = [p 'datafile=' info.datafile];
  lines{end+1} = [p 'dims=' info.dims];
  lines{end+1} = [p 'labels=' info.labels];
  lines{end+1} = [p 'locs=' info.locs];
  lines{end+1} = [p 'events=' info.events];
  lines{end+1} = [p 'ica=' info.ica];
  lines{end+1} = [p 'icachans=' info.icachans];
  if strcmp(measure, 'icatopo'), lines{end+1} = [p 'topoplot=' info.topoplot]; end
  lines{end+1} = [p 'rejected=' info.rejected];
  lines{end+1} = [p 'sample=' sampleSum];
  lines{end+1} = [p 'data=' dataSum];
end

[optKeys, optVals] = build_options(measure, EEG, opts);
for k = 1:numel(optKeys)
  lines{end+1} = ['opt.' optKeys{k} '=' optVals{k}];
end

lf = char(10);
out1 = [join_cells(lines, lf) lf];

% -------------------------------------------------------------------------
% Dataset metadata and header digests (no raw data read)
% -------------------------------------------------------------------------
function info = build_setinfo(measureFolder, E)
forceZero = isfield(E, 'data') && isnumeric(E.data) && ...
  isfield(E, 'saved') && ischar(E.saved) && strcmpi(E.saved, 'no');

fp = '';
if isfield(E, 'filepath') && ischar(E.filepath) && ~isempty(E.filepath)
  fp = E.filepath;
end
fn = '';
if isfield(E, 'filename') && ischar(E.filename) && ~isempty(E.filename)
  fn = E.filename;
end

if ~isempty(fn)
  setFull = fullfile(fp, fn);
  relSet = relpath_posix(setFull, measureFolder);
  info.path = encode_text(relSet);
  [setExists, setBytes, setDate] = file_size_date(setFull, forceZero);
  if setExists
    info.setfile = sprintf('%.0f,%.0f', setBytes, setDate);
  else
    info.setfile = '';
  end
else
  setFull = '';
  setExists = false;
  setDate = 0;
  info.path = '';
  info.setfile = '';
end

datName = get_datfile_name(E);
if ~isempty(datName)
  datFull = fullfile(fp, datName);
  [datExists, datBytes, datDate] = file_size_date(datFull, forceZero);
  if datExists
    info.datafile = sprintf('%s,%.0f,%.0f', encode_text(datName), datBytes, datDate);
  else
    info.datafile = sprintf('%s,0,0', encode_text(datName));
  end
else
  datFull = '';
  datExists = true;
  datDate = 1;
  info.datafile = '';
end

info.setFull = setFull;
info.datFull = datFull;
info.datName = datName;
info.setExists = setExists;
info.datExists = datExists;
info.hasZeroDate = ~setExists || (setDate == 0) || (~isempty(datName) && (~datExists || datDate == 0));
info.absKey = make_abs_posix(strrep(setFull, '\', '/'), strrep(pwd, '\', '/'));

xminVal = 0;
if isfield(E, 'xmin') && ~isempty(E.xmin)
  xminVal = double(E.xmin);
end
info.dims = encode_val([double(E.nbchan), double(E.pnts), double(E.trials), double(E.srate), xminVal]);

if isfield(E, 'chanlocs') && isstruct(E.chanlocs) && ~isempty(E.chanlocs)
  info.labels = chanlocs_labels_sum(E.chanlocs);
  info.locs = chanlocs_locs_sum(E.chanlocs);
else
  info.labels = '0-0-0';
  info.locs = '0-0-0';
end

if isfield(E, 'event') && isstruct(E.event) && ~isempty(E.event)
  ev = E.event;
  m = numel(ev);
  lat = zeros(1, m);
  if isfield(ev, 'latency')
    for i = 1:m
      v = ev(i).latency;
      if isnumeric(v) && isscalar(v) && isreal(v)
        lat(i) = double(v);
      end
    end
  end
  lat = round_half_away(100 * lat);
  lat(lat == 0) = 0;
  latSum = std_datasum(double(lat));
  tparts = cell(1, m);
  if isfield(ev, 'type')
    for i = 1:m
      tparts{i} = encode_val(ev(i).type);
    end
  else
    for i = 1:m
      tparts{i} = '';
    end
  end
  typeSum = std_datasum(uint8(join_cells(tparts, ',')));
  info.events = sprintf('%.0f,%s,%s', m, latSum, typeSum);
else
  info.events = '0,0-0-0,0-0-0';
end

if isfield(E, 'icaweights') && isfield(E, 'icasphere') && ...
    ~isempty(E.icaweights) && ~isempty(E.icasphere)
  U = double(E.icaweights) * double(E.icasphere);
  mx = max(abs(U), [], 2);
  mx(mx == 0 | ~isfinite(mx)) = 1;
  U = bsxfun(@rdivide, U, mx);
  U(~isfinite(U)) = 0;
  Q = 1e7 * [U log(mx)];
  Q1 = int32(round_half_away(Q));
  Q2 = int32(round_half_away(Q + 0.25));
  info.ica = [std_datasum(Q1(:)) ',' std_datasum(Q2(:))];
else
  info.ica = '0-0-0,0-0-0';
end

if isfield(E, 'icachansind') && ~isempty(E.icachansind)
  info.icachans = encode_val(double(E.icachansind(:)'));
else
  info.icachans = '';
end

settings = { '+x' [] [] }; % chaninfo fields that change the grid returned by topoplot
if isfield(E, 'chaninfo') && isstruct(E.chaninfo) && ~isempty(E.chaninfo)
  if isfield(E.chaninfo, 'nosedir'),  settings{1} = E.chaninfo(1).nosedir; end
  if isfield(E.chaninfo, 'shrink'),   settings{2} = E.chaninfo(1).shrink; end
  if isfield(E.chaninfo, 'topoplot'), settings{3} = E.chaninfo(1).topoplot; end
end
info.topoplot = [ '{' encode_lower_str(settings{1}) ';' encode_val(settings{2}) ';' encode_val(settings{3}) '}' ];

if isfield(E, 'reject') && isstruct(E.reject) && ...
    isfield(E.reject, 'gcompreject') && ~isempty(E.reject.gcompreject)
  rej = find(E.reject.gcompreject(:)');
  info.rejected = encode_val(double(rej));
else
  info.rejected = '';
end

% -------------------------------------------------------------------------
% Data and sample checksums
% -------------------------------------------------------------------------
function idx = sample_indices(nbchan, pnts, trials)
F = double(pnts) * double(trials);
if F <= 0 || nbchan <= 0
  idx = [];
  return;
end
denom = max(1, floor(262144 / double(nbchan)));
s = ceil(F / denom);
if pnts > 1
  while gcd(s, double(pnts)) ~= 1
    s = s + 1;
  end
end
idx = 1:s:F;

function sampleSum = compute_sample_only(E)
nbchan = double(E.nbchan);
pnts = double(E.pnts);
trials = double(E.trials);
idx = sample_indices(nbchan, pnts, trials);
if isempty(idx)
  sampleSum = '0-0-0';
  return;
end
D = reshape(E.data, nbchan, pnts * trials);
Ds = D(:, idx);
if isa(Ds, 'mmo')
  Ds = Ds(:, :);
end
sampleSum = float32_sum(Ds);

% Dataset whose field datfile names the .fdt file that eeg_getdatact reads (empty when
% the samples are in the .set file). With 'in set file' in the field data, this is what
% the .set file says now, not what the dataset said when it was loaded.
function E = locate_samples(E)
persistent setKeys datNames; % each version of a .set file is read once
if isempty(setKeys), setKeys = {}; datNames = {}; end

if ischar(E.data) && ~strcmpi(E.data, 'in set file') && ~strcmpi(E.data, 'EEGDATA')
  E.datfile = E.data;
  if exist(fullfile(E.filepath, get_datfile_name(E)), 'file'), return; end
end
setFull = fullfile(E.filepath, E.filename);
if isempty(E.filename) || ~exist(setFull, 'file'), return; end

[~, setBytes, setDate] = file_size_date(setFull, false);
key = sprintf('%s|%.0f|%.0f', make_abs_posix(strrep(setFull, '\', '/'), strrep(pwd, '\', '/')), setBytes, setDate);
hit = find(strcmp(key, setKeys), 1);
if ~isempty(hit)
  datName = datNames{hit};
else
  warnState = warning;
  warning('off');
  onDisk = pop_loadset('filename', E.filename, 'filepath', E.filepath, 'loadmode', 'info', 'check', 'off', 'verbose', 'off');
  warning(warnState);
  datName = '';
  if ischar(onDisk.data)
    datName = get_datfile_name(onDisk);
    vars = whos('-file', setFull);
    if isempty(datName) && any(strcmp({vars.name}, 'data') & strcmp({vars.class}, 'char')) % no field datfile
      datName = get_datfile_name(load('-mat', setFull, 'data'));
    end
  end
  if setDate ~= 0
    if numel(setKeys) >= 1024, setKeys(1) = []; datNames(1) = []; end
    setKeys{end+1} = key;
    datNames{end+1} = datName;
  end
end
if ~isempty(datName) && ~exist(fullfile(E.filepath, datName), 'file') && ...
    exist(fullfile(E.filepath, [ E.filename(1:end-3) 'fdt' ]), 'file')
  datName = [ E.filename(1:end-3) 'fdt' ]; % both files were renamed
end
if ischar(E.data), E.data = 'in set file'; end
E.datfile = datName;

function [dataSum, missingFile] = compute_data_only(E)
if ~isnumeric(E.data), E = locate_samples(E); end
[raw, missingFile] = load_raw_data(E);
if ~isempty(missingFile)
  dataSum = '';
  return;
end
dataSum = float32_sum(raw);

function dataSum = disk_data_sum(E, info)
persistent diskKeys diskSums; % each version of a file is read once
if isempty(diskKeys), diskKeys = {}; diskSums = {}; end
key = sprintf('%s|%s|%s|%s', info.absKey, info.setfile, info.datafile, info.dims);
hit = find(strcmp(key, diskKeys), 1);
if ~isempty(hit), dataSum = diskSums{hit}; return; end
E.data = 'in set file';
dataSum = compute_data_only(E);
if numel(diskKeys) >= 1024, diskKeys(1) = []; diskSums(1) = []; end
diskKeys{end+1} = key;
diskSums{end+1} = dataSum;

function [sampleSum, dataSum] = compute_sample_and_data(E)
nbchan = double(E.nbchan);
pnts = double(E.pnts);
trials = double(E.trials);
F = pnts * trials;
if F <= 0 || nbchan <= 0
  sampleSum = '0-0-0';
  dataSum = '0-0-0';
  return;
end
[raw, missingFile] = load_raw_data(E);
if ~isempty(missingFile) || isempty(raw)
  sampleSum = '0-0-0';
  dataSum = '0-0-0';
  return;
end
D = reshape(raw, nbchan, F);
idx = sample_indices(nbchan, pnts, trials);
sampleSum = float32_sum(D(:, idx));
dataSum = float32_sum(D);

function [raw, missingFile] = load_raw_data(E)
missingFile = '';
if isfield(E, 'data') && isnumeric(E.data)
  if isa(E.data, 'mmo')
    raw = E.data(:, :, :);
  else
    raw = E.data;
  end
  return;
end

fp = '';
if isfield(E, 'filepath') && ischar(E.filepath) && ~isempty(E.filepath)
  fp = E.filepath;
end
fn = '';
if isfield(E, 'filename') && ischar(E.filename) && ~isempty(E.filename)
  fn = E.filename;
end
datName = get_datfile_name(E);
nbchan = double(E.nbchan);
F = double(E.pnts) * double(E.trials);

if ~isempty(datName)
  datFull = fullfile(fp, datName);
  if ~exist(datFull, 'file')
    raw = [];
    missingFile = datFull;
    return;
  end
  fid = fopen(datFull, 'r', 'ieee-le');
  if fid == -1
    raw = [];
    missingFile = datFull;
    return;
  end
  isDat = length(datName) >= 4 && strcmpi(datName(end-3:end), '.dat');
  if isDat
    raw = fread(fid, [F, nbchan], 'float32=>single')';
  else
    raw = fread(fid, [nbchan, F], 'float32=>single');
  end
  fclose(fid);
else
  setFull = fullfile(fp, fn);
  if isempty(fn) || ~exist(setFull, 'file')
    raw = [];
    if isempty(fn), missingFile = '<unsaved .set>'; else missingFile = setFull; end
    return;
  end
  warnState = warning;
  warning('off');
  S = load('-mat', setFull);
  warning(warnState);
  if isfield(S, 'EEG') && isstruct(S.EEG) && isfield(S.EEG, 'data') && isnumeric(S.EEG.data)
    raw = S.EEG.data;
  elseif isfield(S, 'data') && isnumeric(S.data)
    raw = S.data;
  else
    raw = [];
    missingFile = setFull;
  end
end

function s = float32_sum(X)
if isempty(X)
  s = '0-0-0';
  return;
end
n = numel(X);
chunk = 524288; % 512K float32 = 2 MB per block
if n <= chunk
  u = float32_to_u32(X);
  s = std_datasum(u);
else
  % Stream in 2 MB chunks via uint32 array without extra full-size double copy
  u = zeros(1, n, 'uint32');
  pos = 1;
  while pos <= n
    endPos = min(n, pos + chunk - 1);
    u(pos:endPos) = float32_to_u32(X(pos:endPos));
    pos = endPos + 1;
  end
  s = std_datasum(u);
end

function u = float32_to_u32(X)
f = single(reshape(X, 1, [])) + single(0);
nanMask = isnan(f);
u = typecast(f, 'uint32');
if any(nanMask)
  u(nanMask) = uint32(2143289344);
end

% -------------------------------------------------------------------------
% Rows and Options
% -------------------------------------------------------------------------
function s = encode_rows(rows)
if isempty(rows)
  s = '';
elseif isnumeric(rows) || islogical(rows)
  s = encode_val(double(rows(:)'));
elseif iscell(rows)
  parts = cell(1, numel(rows));
  for i = 1:numel(rows)
    parts{i} = encode_val(rows{i});
  end
  s = join_cells(parts, ',');
elseif ischar(rows)
  s = encode_text(rows);
else
  s = '?';
end

function [optKeys, optVals] = build_options(measure, EEG, opts)
if strcmp(measure, 'icatopo')
  optKeys = {};
  optVals = {};
  return;
end

isComp = strncmp(measure, 'ica', 3);
[g, extra] = unpack_opts(opts);

% Common 4 options across all non-topography measures
kv = struct();
kv.interp = encode_interp(get_opt(g, 'interp', struct([])), isComp);
kv.rmcomps = encode_rmcomps(get_opt(g, 'rmcomps', {}), isComp);
defaultSaveTrials = 'off';
if strcmp(measure, 'daterpim') || strcmp(measure, 'icaerpim')
  defaultSaveTrials = 'on';
end
kv.savetrials = encode_lower_str(get_opt(g, 'savetrials', defaultSaveTrials));
kv.trialindices = encode_trialindices(get_opt(g, 'trialindices', {}), EEG);

if strcmp(measure, 'daterp') || strcmp(measure, 'icaerp')
  kv.rmbase = encode_val(get_opt(g, 'rmbase', []));
  allowExtra = false;
elseif strcmp(measure, 'datspec') || strcmp(measure, 'icaspec')
  specmode = get_opt(g, 'specmode', 'psd');
  logtrials = get_opt(g, 'logtrials', 'notset');
  if ischar(logtrials) && strcmpi(logtrials, 'notset')
    if ischar(specmode) && strcmpi(specmode, 'fft')
      logtrials = 'on';
    else
      logtrials = 'off';
    end
  end
  kv.burgorder = encode_val(get_opt(g, 'burgorder', 20));
  kv.continuous = encode_lower_str(get_opt(g, 'continuous', 'off'));
  kv.epochlim = encode_val(get_opt(g, 'epochlim', [0 1]));
  kv.epochrecur = encode_val(get_opt(g, 'epochrecur', 0.5));
  kv.ft_freqanalysis_opt = encode_val(get_opt(g, 'ft_freqanalysis_opt', {}));
  kv.ft_method = encode_lower_str(get_opt(g, 'ft_method', 'mtmfft'));
  kv.ft_output = encode_lower_str(get_opt(g, 'ft_output', 'pow'));
  kv.logtrials = encode_lower_str(logtrials);
  kv.nfft = encode_val(get_opt(g, 'nfft', []));
  kv.nw = encode_val(get_opt(g, 'nw', 4));
  kv.output = encode_lower_str(get_opt(g, 'output', 'power'));
  kv.specmode = encode_lower_str(specmode);
  kv.timerange = encode_val(get_opt(g, 'timerange', []));
  allowExtra = true;
elseif strcmp(measure, 'dattimef') || strcmp(measure, 'icatimef')
  kv.alpha = encode_val(get_opt(g, 'alpha', NaN));
  kv.baseline = encode_val(get_opt(g, 'baseline', 0));
  kv.cycles = encode_val(get_opt(g, 'cycles', [3 0.5]));
  kv.freqs = encode_val(get_opt(g, 'freqs', [0 double(EEG(1).srate) / 2]));
  kv.freqscale = encode_lower_str(get_opt(g, 'freqscale', 'log'));
  kv.padratio = encode_val(get_opt(g, 'padratio', 1));
  kv.timelimits = encode_val(get_opt(g, 'timelimits', [double(EEG(1).xmin) double(EEG(1).xmax)] * 1000));
  allowExtra = true;
elseif strcmp(measure, 'daterpim') || strcmp(measure, 'icaerpim')
  kv.concatenate = encode_lower_str(get_opt(g, 'concatenate', 'on'));
  kv.erpimageopt = encode_val(get_opt(g, 'erpimageopt', {}));
  kv.nlines = encode_val(get_opt(g, 'nlines', 10));
  kv.smoothing = encode_val(get_opt(g, 'smoothing', 10));
  kv.sortfield = encode_val(get_opt(g, 'sortfield', 'latency'));
  kv.sorttype = encode_val(get_opt(g, 'sorttype', ''));
  kv.sortwin = encode_val(get_opt(g, 'sortwin', []));
  allowExtra = true;
else
  allowExtra = false;
end

stdNames = sort(fieldnames(kv));
xNames = {};
xVals = {};
if allowExtra && ~isempty(extra)
  skipNames = {'plot', 'plotersp', 'plotitc', 'plotphase', 'verbose', 'title'};
  for i = 1:2:numel(extra)-1
    if ischar(extra{i})
      kname = lower(extra{i});
      if ~ismember(kname, skipNames)
        % If raw key-value cell was passed, skip standard/excluded keys
        if isfield(kv, kname) || ismember(kname, {'recompute', 'fileout', 'savefile', ...
            'trialinfo', 'parallel', 'type', 'freqrange', 'components', 'channels', ...
            'powbase', 'timewindow', 'getparams'})
          continue;
        end
        pos = find(strcmp(kname, xNames), 1);
        if isempty(pos)
          xNames{end+1} = kname;
          xVals{end+1} = encode_val(extra{i+1});
        else
          xVals{pos} = encode_val(extra{i+1});
        end
      end
    end
  end
  if ~isempty(xNames)
    [xNames, order] = sort(xNames);
    xVals = xVals(order);
  end
end

optKeys = cell(1, numel(stdNames) + numel(xNames));
optVals = cell(1, numel(stdNames) + numel(xNames));
for i = 1:numel(stdNames)
  optKeys{i} = stdNames{i};
  optVals{i} = kv.(stdNames{i});
end
for i = 1:numel(xNames)
  optKeys{numel(stdNames) + i} = ['x.' xNames{i}];
  optVals{numel(stdNames) + i} = xVals{i};
end

function [g, extra] = unpack_opts(opts)
g = struct();
extra = {};
if isempty(opts)
  return;
elseif isstruct(opts)
  g = opts;
elseif iscell(opts)
  if numel(opts) == 2 && isstruct(opts{1}) && iscell(opts{2})
    g = opts{1};
    extra = opts{2};
  else
    % Key-value cell array (case-insensitive standard keys, last value wins)
    extra = opts;
    for i = 1:2:numel(opts)-1
      if ischar(opts{i})
        g.(lower(opts{i})) = opts{i+1};
      end
    end
  end
end

function val = get_opt(g, name, defaultVal)
if isfield(g, name)
  val = g.(name);
else
  fn = fieldnames(g);
  hit = find(strcmpi(name, fn), 1, 'last');
  if ~isempty(hit)
    val = g.(fn{hit});
  else
    val = defaultVal;
  end
end

function s = encode_lower_str(val)
if ischar(val) || isa(val, 'string')
  s = encode_val(lower(val));
else
  s = encode_val(val);
end

function s = encode_interp(interpLocs, isComp)
if isComp || isempty(interpLocs) || ~isstruct(interpLocs)
  s = '';
  return;
end
n = numel(interpLocs);
parts = cell(1, n + 1);
if isfield(interpLocs, 'labels')
  for i = 1:n
    parts{i} = encode_val(interpLocs(i).labels);
  end
else
  for i = 1:n
    parts{i} = '';
  end
end
parts{n + 1} = chanlocs_locs_sum(interpLocs);
s = join_cells(parts, ',');

function tf = same_ica(ica1, ica2)
sums1 = split_char(ica1, ',');
sums2 = split_char(ica2, ',');
tf = numel(sums1) == 2 && numel(sums2) == 2 && ...
  (strcmp(sums1{1}, sums2{1}) || strcmp(sums1{2}, sums2{2}));

function s = encode_rmcomps(rmcomps, isComp)
if isComp || isempty(rmcomps)
  s = '';
  return;
end
if isnumeric(rmcomps)
  rmcomps = {rmcomps};
end
if iscell(rmcomps)
  s = encode_val(reshape(rmcomps, 1, []));
else
  s = encode_val(rmcomps);
end

function s = encode_trialindices(tinds, EEG)
if isempty(tinds)
  s = '';
  return;
end
if isnumeric(tinds)
  tinds = {tinds};
end
if ~iscell(tinds)
  s = encode_val(tinds);
  return;
end
nset = numel(EEG);
allDefault = true;
for d = 1:min(nset, numel(tinds))
  c = tinds{d};
  if ~isempty(c)
    if ~(isnumeric(c) && isequal(double(c(:)'), 1:double(EEG(d).trials)))
      allDefault = false;
      break;
    end
  end
end
for d = nset+1:numel(tinds)
  if ~isempty(tinds{d})
    allDefault = false;
    break;
  end
end
if allDefault
  s = '';
else
  s = encode_val(reshape(tinds(1:min(nset, numel(tinds))), 1, []));
end

% -------------------------------------------------------------------------
% Channel location digests
% -------------------------------------------------------------------------
function s = chanlocs_labels_sum(cl)
if isempty(cl) || ~isstruct(cl) || ~isfield(cl, 'labels')
  s = '0-0-0';
  return;
end
n = numel(cl);
parts = cell(1, n);
for i = 1:n
  parts{i} = encode_val(cl(i).labels);
end
s = std_datasum(uint8(join_cells(parts, ',')));

function s = chanlocs_locs_sum(cl)
if isempty(cl) || ~isstruct(cl)
  s = '0-0-0';
  return;
end
n = numel(cl);
M = zeros(n, 5);
flds = {'X', 'Y', 'Z', 'theta', 'radius'};
for f = 1:5
  if isfield(cl, flds{f})
    for c = 1:n
      v = cl(c).(flds{f});
      if isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v)
        M(c, f) = double(v);
      end
    end
  end
end
L = int32(round_half_away(1e4 * M));
s = std_datasum(L(:));

% -------------------------------------------------------------------------
% Value encoding and decoding
% -------------------------------------------------------------------------
function s = encode_val(v)
if isa(v, 'string') && isscalar(v) && ~ismissing(v), v = char(v); end
if ischar(v)
  if ndims(v) > 2 || size(v, 1) > 1
    s = '?';
  elseif isempty(v)
    s = '';
  else
    s = encode_text(v);
  end
elseif isnumeric(v) || islogical(v)
  if (isnumeric(v) && ~isreal(v)) || ndims(v) > 2
    s = '?';
  elseif isempty(v)
    s = '';
  else
    d = double(v(:));
    d(d == 0) = 0;
    n = numel(d);
    parts = cell(1, n);
    for i = 1:n
      parts{i} = lower(sprintf('%.10g', d(i)));
    end
    body = join_cells(parts, ',');
    if size(v, 1) > 1 && size(v, 2) > 1
      s = [sprintf('%.0fx%.0f:', size(v, 1), size(v, 2)) body];
    else
      s = body;
    end
  end
elseif iscell(v)
  if ndims(v) > 2
    s = '?';
  elseif isempty(v)
    s = '';
  else
    n = numel(v);
    parts = cell(1, n);
    for i = 1:n
      parts{i} = encode_val(v{i});
    end
    s = ['{' join_cells(parts, ';') '}'];
  end
elseif isstruct(v) && ~is_mcos_object(v)
  if ndims(v) > 2
    s = '?';
  elseif isempty(v)
    s = '';
  else
    fnames = sort(fieldnames(v));
    nelem = numel(v);
    elems = cell(1, nelem);
    for e = 1:nelem
      fparts = cell(1, numel(fnames));
      for f = 1:numel(fnames)
        fparts{f} = [fnames{f} ':' encode_val(v(e).(fnames{f}))];
      end
      elems{e} = ['<' join_cells(fparts, ';') '>'];
    end
    s = join_cells(elems, '|');
  end
else
  s = '?';
end

function tf = is_mcos_object(v)
tf = false;
if exist('isobject', 'builtin')
  tf = isobject(v);
end

function out = encode_text(s)
persistent safeMask;
if isempty(safeMask)
  safeMask = false(1, 256);
  safeBytes = [45 46 47 48:57 65:90 95 97:122 126];
  safeMask(safeBytes + 1) = true;
end
if isempty(s)
  out = '''';
  return;
end
if exist('unicode2native', 'builtin') || exist('unicode2native', 'file')
  b = uint8(unicode2native(s, 'UTF-8'));
else
  b = uint8(s);
end
b = reshape(b, 1, []);
mask = safeMask(double(b) + 1);
if all(mask)
  out = ['''' char(b)];
  return;
end
hex = '0123456789ABCDEF';
out = char(zeros(1, 1 + numel(b) + 2 * sum(~mask)));
out(1) = '''';
pos = 2;
for i = 1:numel(b)
  c = double(b(i));
  if mask(i)
    out(pos) = char(c);
    pos = pos + 1;
  else
    out(pos) = '%';
    out(pos+1) = hex(floor(c / 16) + 1);
    out(pos+2) = hex(mod(c, 16) + 1);
    pos = pos + 3;
  end
end

function s = decode_text(enc)
if isempty(enc)
  s = '';
  return;
end
if enc(1) == ''''
  enc = enc(2:end);
end
if isempty(find(enc == '%', 1))
  s = enc;
  return;
end
b = zeros(1, length(enc), 'uint8');
n = 0;
i = 1;
len = length(enc);
while i <= len
  if enc(i) == '%' && i + 2 <= len
    n = n + 1;
    b(n) = uint8(sscanf(enc(i+1:i+2), '%x'));
    i = i + 3;
  else
    n = n + 1;
    b(n) = uint8(enc(i));
    i = i + 1;
  end
end
b = b(1:n);
if exist('native2unicode', 'builtin') || exist('native2unicode', 'file')
  s = reshape(native2unicode(b, 'UTF-8'), 1, []);
else
  s = char(b);
end

function relPaths = extract_relpaths(stampText)
relPaths = {};
if ~ischar(stampText) || isempty(stampText)
  return;
end
lines = split_char(stampText(:)', char(10));
if ~isempty(lines) && isempty(lines{end})
  lines(end) = [];
end
if isempty(lines) || ~strcmp(lines{1}, 'eeglab-datastamp=1')
  return;
end
nset = 0;
for i = 1:numel(lines)
  if strncmp(lines{i}, 'datasets=', 9)
    nset = str2double(lines{i}(10:end));
    break;
  end
end
if ~(isfinite(nset) && nset >= 1)
  return;
end
relPaths = cell(1, nset);
for k = 1:nset
  prefix = sprintf('set%.0f.path=', k);
  plen = length(prefix);
  relPaths{k} = '';
  for i = 1:numel(lines)
    if strncmp(lines{i}, prefix, plen)
      relPaths{k} = decode_text(lines{i}(plen+1:end));
      break;
    end
  end
end

% -------------------------------------------------------------------------
% Filesystem and path helpers
% -------------------------------------------------------------------------
function datName = get_datfile_name(E)
datName = '';
if isfield(E, 'datfile') && ischar(E.datfile) && ~isempty(E.datfile)
  datName = E.datfile;
elseif isfield(E, 'data') && ischar(E.data) && ~isempty(E.data) && ...
    ~strcmpi(E.data, 'in set file') && ~strcmpi(E.data, 'EEGDATA')
  datName = E.data;
end
if ~isempty(datName)
  [~, fn, fext] = fileparts(strrep(datName, '\', '/'));
  datName = [fn fext];
end

function [existsFlag, fbytes, fdate] = file_size_date(filepath, forceZero)
if isempty(filepath)
  existsFlag = false;
  fbytes = 0;
  fdate = 0;
  return;
end
if exist('OCTAVE_VERSION', 'builtin') == 0
  d = dir(filepath);
  if isempty(d) || d(1).isdir
    existsFlag = false;
    fbytes = 0;
    fdate = 0;
    return;
  end
  existsFlag = true;
  fbytes = double(d(1).bytes);
  mtime = floor(posixtime(datetime(d(1).datenum, 'ConvertFrom', 'datenum', 'TimeZone', 'local')));
  nowUtc = posixtime(datetime('now', 'TimeZone', 'UTC'));
else
  [st, err] = stat(filepath);
  if err ~= 0 || S_ISDIR(st.mode)
    existsFlag = false;
    fbytes = 0;
    fdate = 0;
    return;
  end
  existsFlag = true;
  fbytes = double(st.size);
  mtime = floor(double(st.mtime));
  nowUtc = double(time());
end
if forceZero || (nowUtc - mtime) < 3
  fdate = 0;
else
  fdate = mtime;
end

function rel = relpath_posix(targetFile, baseDir)
curDir = strrep(pwd, '\', '/');
targetPosix = make_abs_posix(strrep(targetFile, '\', '/'), curDir);
basePosix = make_abs_posix(strrep(baseDir, '\', '/'), curDir);
[tRoot, tOrigRoot, tParts] = split_norm_posix(targetPosix);
[bRoot, ~, bParts] = split_norm_posix(basePosix);

if ~strcmpi(tRoot, bRoot)
  if isempty(tOrigRoot)
    rel = ['/' join_cells(tParts, '/')];
  else
    rel = [tOrigRoot '/' join_cells(tParts, '/')];
  end
  return;
end

winCase = ispc;
k = 0;
nCommon = min(numel(bParts), numel(tParts));
while k < nCommon
  if (winCase && strcmpi(bParts{k+1}, tParts{k+1})) || (~winCase && strcmp(bParts{k+1}, tParts{k+1}))
    k = k + 1;
  else
    break;
  end
end

upCount = numel(bParts) - k;
relParts = [repmat({'..'}, 1, upCount), tParts(k+1:end)];
if isempty(relParts)
  rel = '.';
else
  rel = join_cells(relParts, '/');
end

function p = make_abs_posix(p, curDir)
if isempty(p)
  p = curDir;
  return;
end
isWinDrive = length(p) >= 2 && ...
  ((p(1) >= 'A' && p(1) <= 'Z') || (p(1) >= 'a' && p(1) <= 'z')) && p(2) == ':';
if p(1) ~= '/' && ~isWinDrive
  p = [curDir '/' p];
end

function [normRoot, origRoot, stack] = split_norm_posix(p)
if length(p) >= 2 && ...
    ((p(1) >= 'A' && p(1) <= 'Z') || (p(1) >= 'a' && p(1) <= 'z')) && p(2) == ':'
  origRoot = p(1:2);
  normRoot = [upper(p(1)) ':'];
  rest = p(3:end);
else
  origRoot = '';
  normRoot = '';
  rest = p;
end
rawParts = split_char(rest, '/');
stack = {};
for i = 1:numel(rawParts)
  seg = rawParts{i};
  if isempty(seg) || strcmp(seg, '.')
    continue;
  elseif strcmp(seg, '..')
    if ~isempty(stack)
      stack(end) = [];
    end
  else
    stack{end+1} = seg;
  end
end

function y = round_half_away(x)
y = sign(x) .* floor(abs(x) + 0.5);

function s = join_cells(items, sep)
n = numel(items);
if n == 0
  s = '';
elseif n == 1
  s = items{1};
else
  tmp = cell(2, n);
  tmp(1, :) = reshape(items, 1, n);
  tmp(2, 1:n-1) = {sep};
  tmp{2, n} = '';
  s = [tmp{:}];
end

function parts = split_char(s, delim)
if isempty(s)
  parts = {};
  return;
end
idx = find(s == delim);
n = numel(idx) + 1;
parts = cell(1, n);
bounds = [0 idx length(s)+1];
for i = 1:n
  parts{i} = s(bounds(i)+1:bounds(i+1)-1);
end
