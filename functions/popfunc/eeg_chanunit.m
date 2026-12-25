% EEG_CHANUNIT - return the signal unit for a spectrum axis label.
% Usage:
%   >> unit = eeg_chanunit(chanlocs);
%
% Inputs:
%   chanlocs - channel locations for the displayed signals
%
% Outputs:
%   unit - TeX label for the common MEG unit, 'unit' if mixed or
%          unknown, or '\muV' when no MEG channel is present.
%
% See also: SPECTOPO, POP_PROP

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

function unit = eeg_chanunit(chanlocs)

unit = '\muV';
if isempty(chanlocs) || ~isfield(chanlocs, 'type')
    return;
end
isMeg = cellfun(@(t) ischar(t) && (strncmpi(t, 'meg', 3) || ...
    strcmpi(t, 'refmag') || strcmpi(t, 'refgrad')), {chanlocs.type});
if ~any(isMeg)
    return;
end

unit = 'unit';
if ~all(isMeg) || ~isfield(chanlocs, 'unit')
    return;
end
first = chanlocs(1).unit;
if ~ischar(first) || isempty(first) || any(strcmpi(first, {'unknown', 'n/a'})) || ...
        ~all(strcmp(first, {chanlocs.unit}))
    return;
end
unit = first;
if any(unit == '/')
    unit = ['(' unit ')'];
end
