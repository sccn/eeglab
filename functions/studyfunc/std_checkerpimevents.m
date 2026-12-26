% STD_CHECKERPIMEVENTS - Compare the values that sort the trials of a STUDY ERP
%                 image file (such as reaction times) with the current ones.
%
% Usage:
%   >> [ok, events] = std_checkerpimevents(filename, EEG);
%   >> [ok, events] = std_checkerpimevents(filename, EEG, 'update');
%
% Inputs:
%   filename  - path to the ERP image file on disk (see STD_ERPIMAGE).
%   EEG       - dataset or array of datasets that the file was made from.
%   'update'  - write the current values in the file when they differ. The
%               file has no image, only the commands that read the trials,
%               so nothing is computed again.
%
% Outputs:
%   ok        - false when a value differs and is not updated, or when the
%               values cannot be found in the datasets any more.
%   events    - values of the file, one per trial. Empty when the trials are
%               not sorted.
%
% See also: STD_ERPIMAGE, STD_CHECKTRIALINFO, STD_CHECKSTAMP, STD_READDATA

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

function [ok, events] = std_checkerpimevents(filename, EEG, mode)

if nargin < 2
  help std_checkerpimevents;
  return;
end

ok = true;
events = [];
warnState = warning;
warning('off');
S = load('-mat', filename, 'events', 'parameters', 'datatrials', 'datastamp');
warning(warnState);
if ~isfield(S, 'parameters') || ~isfield(S, 'events'), return; end

opt = struct('sorttype', '', 'sortwin', [], 'sortfield', 'latency');
for i = 1:2:length(S.parameters)-1
  if isfield(opt, lower(S.parameters{i})), opt.(lower(S.parameters{i})) = S.parameters{i+1}; end
end
if isempty(opt.sorttype), return; end
events = S.events;
if strcmp(opt.sortfield, 'latency') && isfield(S, 'datastamp'), return; end % latencies are in the stamp

current = [];
try
  for dat = 1:length(EEG)
    trials = [];
    if isfield(S, 'datatrials'), trials = S.datatrials{dat}; end
    [tmpevents, ~] = eeg_getepochevent(EEG(dat), 'type', opt.sorttype, 'timewin', opt.sortwin, 'fieldname', opt.sortfield, 'trials', trials);
    current = [ current tmpevents ];
  end
catch
  ok = false; % no such event field any more
  return;
end

if ~isequaln(events(:), current(:))
  ok = nargin > 2;
  if ok
    fprintf('Updating the values that sort the trials of file "%s"\n', filename);
    events = current;
    save(filename, '-mat', '-append', 'events');
  end
end
