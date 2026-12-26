% NEWTIMEFPOWERUNIT - Find power unit for y-axis based on input structure.
%
% Usage:    
%   >>  str = newtimefpowerunit(paramstruct);
%   >>  str = newtimefpowerunit(paramstruct, signalunit);
%
% Inputs:
%   paramstruct - [structure] baseline, trialbase, basenorm and scale options.
%   signalunit  - optional TeX signal unit from eeg_chanunit (default '\muV').
%                 Only raw power uses the squared signal unit.
%
% Outputs:
%   str         - power label for the selected scale and normalization.
%
% Authors: Arnaud Delorme, SCCN, INC, UCSD, August 2016

% Copyright (C) Arnaud Delorme, SCCN, INC, UCSD, 2016, arno@sccn.ucsd.edu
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

function unitPower = newtimefpowerunit(tmpparams, signalunit)

if nargin < 1
    help newtimefunit;
    return;
end

if nargin < 2, signalunit = '\muV'; end
if ~isfield(tmpparams, 'baseline'), tmpparams.baseline = 0;     end
if ~isfield(tmpparams, 'scale'   ), tmpparams.scale    = 'log'; end
if ~isfield(tmpparams, 'basenorm'), tmpparams.basenorm = 'off'; end
if ~isfield(tmpparams, 'trialbase'), tmpparams.trialbase = 'off'; end

% A trial can still be normalized over all times when baseline is NaN.
noBaseline = isscalar(tmpparams.baseline) && isnan(tmpparams.baseline);
rawPower = noBaseline && strcmpi(tmpparams.trialbase, 'off');
% Use the caller's scale. Both newtimef and std_erspplot use linear scale for z scores.
if strcmpi(tmpparams.scale, 'log')
    if rawPower
        unitPower = ['10*log10(' signalunit '^{2})'];
    elseif strcmpi(tmpparams.basenorm, 'on')
        unitPower = '10*log(std.)';
    else
        unitPower = 'dB';
    end
else
    if rawPower
        unitPower = [signalunit '^{2}'];
    elseif strcmpi(tmpparams.basenorm, 'on')
        unitPower = 'std.';
    else
        unitPower = 'ratio to baseline';
    end
end
