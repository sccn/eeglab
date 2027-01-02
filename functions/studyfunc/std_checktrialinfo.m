% STD_CHECKTRIALINFO - Compare the trial labels (condition, group, run...) saved
%                 in a STUDY measure file with the current ones.
%
% Usage:
%   >> [ok, current] = std_checktrialinfo(filename, trialinfo, fields);
%   >> [ok, current] = std_checktrialinfo(filename, trialinfo, 'update');
%
% Inputs:
%   filename  - path to the STUDY measure file on disk.
%   trialinfo - [struct array] current labels, one element per trial, as
%               returned by STD_COMBTRIALINFO.
%   fields    - [cell] labels to compare, such as the variables of a STUDY
%               design. A label that is not in trialinfo is ignored.
%               When the file holds windows of continuous data, the labels
%               of each window are compared with those of its trial. Older
%               files only tell the dataset of a window: they do not match
%               when a label differs between the trials of a dataset.
%   'update'  - compare all the labels, and write the current ones in the
%               file when they differ. The values of the measure do not
%               depend on them, so nothing is computed again. The index of
%               the dataset is not compared: it is its position in one
%               STUDY, and several STUDYs may share the file.
%
% Outputs:
%   ok        - false when a label differs, or when the number of trials
%               differs (the file must then be computed again).
%   current   - [struct array] current labels, one element per trial (or
%               window) of the file. Empty when their number differs.
%
% See also: STD_CHECKSTAMP, STD_COMBTRIALINFO, STD_PRECOMP, STD_READDATA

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

function [ok, trialinfo] = std_checktrialinfo(filename, trialinfo, fields)

if nargin < 3
  help std_checktrialinfo;
  return;
end

warnState = warning;
warning('off');
S = load('-mat', filename, 'trialinfo', 'trialsource', 'parameters', 'datafiles');
warning(warnState);
if ~isfield(S, 'trialinfo'), S.trialinfo = []; end

given = trialinfo;

% spectrum of continuous data: labels of each window, those of its trial
if ~isfield(S, 'trialsource') && iscontinuous(S, trialinfo) % older file, which only tells the dataset
  isFirst    = [1 diff([trialinfo.index]) ~= 0];
  firstTrial = find(isFirst);
  ok = samelabels(trialinfo, trialinfo(firstTrial(cumsum(isFirst))), fields);
  if ~ok, trialinfo = struct([]); return; end % labels that differ between the trials of a dataset
  S.trialsource = firstTrial(cumsum([1 diff([S.trialinfo.index]) ~= 0]));
end
if isfield(S, 'trialsource') && max(S.trialsource) <= numel(trialinfo)
  trialinfo = trialinfo(S.trialsource);
end

ok = numel(S.trialinfo) == numel(trialinfo);
if ~ok, trialinfo = struct([]); return; end

if ischar(fields) % 'update'
  if ~samelabels(S.trialinfo, trialinfo, fields)
    fprintf('Updating the trial labels of file "%s"\n', filename);
    save(filename, '-mat', '-append', 'trialinfo');
    if isfield(S, 'parameters') && iscell(S.parameters) % ERP images also have them there
      pos = find(strcmp('trialinfo', S.parameters));
      if ~isempty(pos)
        parameters = S.parameters;
        parameters{pos(end)+1} = given;
        save(filename, '-mat', '-append', 'parameters');
      end
    end
  end
  return;
end

ok = samelabels(S.trialinfo, trialinfo, fields);

% compare the given labels, or all of them except the index for 'update'
% ----------------------------------------------------------------------
function ok = samelabels(stored, current, fields)
if ischar(fields), ok = isequaln(removeindex(stored), removeindex(current)); return; end
ok = true;
for iField = 1:length(fields)
  if isfield(current, fields{iField})
    if ~isfield(stored, fields{iField}), ok = false; return; end
    val1 = { stored.(fields{iField}) };
    val2 = { current.(fields{iField}) };
    if ~all(cellfun(@(x, y) isequaln(x, y) || (isempty(x) && isempty(y)), val1, val2)), ok = false; return; end
  end
end

% labels without the position of the dataset in the STUDY
% ------------------------------------------------------
function trialinfo = removeindex(trialinfo)
if isfield(trialinfo, 'index'), trialinfo = rmfield(trialinfo, 'index'); end

% true for an older spectrum file of windows, whose labels tell the dataset of each window
% ----------------------------------------------------------------------------------------
function res = iscontinuous(S, trialinfo)
res = false;
if ~isfield(S.trialinfo, 'index') || ~isfield(trialinfo, 'index') || ~isfield(S, 'datafiles'), return; end
nDatasets = 1 + sum(diff([trialinfo.index]) ~= 0);
if 1 + sum(diff([S.trialinfo.index]) ~= 0) ~= nDatasets || numel(S.datafiles) ~= nDatasets, return; end
res = numel(trialinfo) == nDatasets && numel(S.trialinfo) > nDatasets;
if ~res && isfield(S, 'parameters') && iscell(S.parameters)
  pos = find(strcmpi('continuous', S.parameters));
  res = ~isempty(pos) && strcmpi(S.parameters{pos(end)+1}, 'on');
end
