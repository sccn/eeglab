% EEG_V6TEXTWARNING - warn when a variable holds text that the MATLAB v6
%                     file format cannot store
%
% Usage:
%   >> lost = eeg_v6textwarning(var, filename);
%
% Inputs:
%   var      - variable just saved in v6 format (EEG, STUDY or measure structure)
%   filename - name of the saved file, shown in the warning
%
% Output:
%   lost     - true when text is lost, in which case one warning is shown
%
% Author: Arnaud Delorme, SCCN, INC, UCSD, 2026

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

function lost = eeg_v6textwarning(var, filename)

lost = false;
if ~ismatlab, return; end
lost = haslosttext(var);
if lost
    warning('EEGLAB:v6TextLoss', [ 'Text in %s cannot be stored in the MATLAB v6 file format ' ...
        '(Japanese or Chinese characters for example, or text ending in an accented capital letter). ' ...
        'This text is lost in the saved file, and the file may fail to load. ' ...
        'To keep the text, switch to v7.3 while the original data are still in memory. ' ...
        'In File > Preferences, set "show advanced options", click OK, reopen the window ' ...
        'and unset "save in MATLAB v6 format", or run pop_editoptions(''option_saveversion6'', 0). ' ...
        'Then use File > Save current dataset as or call pop_saveset with a filename. ' ...
        'File > Resave current dataset(s) skips unchanged datasets. ' ...
        'For a STUDY, use File > Save current study as. ' ...
        'Recompute affected measures with ''recompute'', ''on''.' ], filename);
end

function lost = haslosttext(x)

lost = false;
if ischar(x)
    lost = any(x(:) > 255) || (~isempty(x) && x(end) >= 194 && x(end) <= 223);
elseif isstruct(x)
    fields = fieldnames(x);
    for k = 1:numel(fields)
        lost = haslosttext({x.(fields{k})});
        if lost, return; end
    end
elseif iscell(x)
    % Scan event labels together, keeping the end of each nonempty row.
    text = x(cellfun('isclass', x, 'char'));
    text = text(~cellfun('isempty', text));
    lengths = cellfun('prodofsize', text);
    rows = lengths == cellfun('size', text, 2);
    joined = [text{rows}];
    if ~isempty(joined)
        endings = joined(cumsum(lengths(rows)));
        % MATLAB v6 can drop the entire string for these trailing codes.
        lost = any(joined > 255) || any(endings >= 194 & endings <= 223);
        if lost, return; end
    end

    nested = x(cellfun('isclass', x, 'cell') | cellfun('isclass', x, 'struct'));
    matrices = text(~rows);
    other = [matrices(:); nested(:)];
    for k = 1:numel(other)
        lost = haslosttext(other{k});
        if lost, return; end
    end
end
