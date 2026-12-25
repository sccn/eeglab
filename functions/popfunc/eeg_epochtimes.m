% EEG_EPOCHTIMES - return latency vector in ms relative to the time-locking event.
%                  For one epoch, latencies come from EEG.etc.oneepoch because
%                  eeg_checkset resets EEG.xmin and EEG.times to start at 0.
%
% Usage:
%   >> times = eeg_epochtimes(EEG);
%
% Inputs:
%   EEG   - EEGLAB dataset structure
%
% Outputs:
%   times - latency vector in milliseconds, or [] when EEG has one trial
%           without a valid EEG.etc.oneepoch record.
%
% Author: Arnaud Delorme, SCCN, INC, UCSD, 2026
%
% See also: POP_RMBASE, POP_EPOCH, POP_SELECT, EEG_CHECKSET, EEGLAB

% Copyright (C) 2026 Arnaud Delorme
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

function times = eeg_epochtimes(EEG)

times = [];
if nargin < 1
  help eeg_epochtimes;
  return;
end
if isempty(EEG) || ~isfield(EEG, 'trials')
  return;
end
if EEG.trials > 1
  times = EEG.times;
  return;
end
if EEG.trials ~= 1 || EEG.pnts < 1
  return;
end
if ~isfield(EEG, 'etc') || ~isstruct(EEG.etc) || ~isfield(EEG.etc, 'oneepoch')
  return;
end
r = EEG.etc.oneepoch;
if ~isstruct(r) || numel(r) ~= 1 || ~all(isfield(r, {'xmin' 'xmax' 'pnts' 'srate'}))
  return;
end
if ~isnumeric(r.xmin) || numel(r.xmin) ~= 1 || ~isnumeric(r.xmax) || numel(r.xmax) ~= 1 ...
    || ~isnumeric(r.pnts) || numel(r.pnts) ~= 1 || ~isnumeric(r.srate) || numel(r.srate) ~= 1
  return;
end
if ~isequal(double(r.pnts), double(EEG.pnts)) || ~isequal(double(r.srate), double(EEG.srate))
  return;
end
if round((double(r.xmax) - double(r.xmin)) * double(r.srate)) + 1 ~= double(EEG.pnts)
  return;
end
if isfield(EEG, 'event') && ~isempty(EEG.event) && isfield(EEG.event, 'type') && ~isempty(eeg_findboundaries(EEG.event))
  return;
end
times = linspace(double(r.xmin) * 1000, double(r.xmax) * 1000, double(EEG.pnts));
