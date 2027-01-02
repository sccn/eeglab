% STD_CHECKLABELS - Check that the channels of a STUDY measure file are those
%                 of its labels (issue 1166). Files with the variable
%                 chanorder are right. Older versions named the channels in
%                 the order of the interpolation montage, but could save them
%                 in the order of the dataset.
%
% Usage:
%   >> res = std_checklabels(fileName, measure, labels);
%
% Inputs:
%   fileName - path to the channel measure file on disk.
%   measure  - [string] 'erp', 'spec', 'timef' or 'erpim'.
%   labels   - [cell] variable labels of the file, as a row.
%
% Outputs:
%   res      - false when a channel of the file has the label of another one.
%              True, with a warning, when a dataset is not found.
%
% See also: STD_READFILE, STD_CHECKSTAMP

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

function res = std_checklabels(fileName, measure, labels)
res = true;
fileVars = whos('-file', fileName);
fileVars = { fileVars.name };
nChans   = sum(~cellfun(@isempty, regexp(fileVars, '^chan\d+$')));
if any(strcmp(measure, { 'timef' 'erpim' }))
    expectedVars = arrayfun(@(k) sprintf('chan%d', k), 1:length(labels), 'UniformOutput', false);
    if ~all(ismember(expectedVars, fileVars)), res = false; return; end
end
if ismember('chanorder', fileVars) || ~ismember('datafiles', fileVars), return; end

oldVars = intersect({ 'chanlocsforinterp' 'datafiles' }, fileVars);
oldFile = load('-mat', fileName, oldVars{:});
if isfield(oldFile, 'chanlocsforinterp') && ~isempty(oldFile.chanlocsforinterp)
    % ERP images are read from the datasets in the order of the montage
    res = isequal(lower(labels), lower({ oldFile.chanlocsforinterp(1:length(labels)).labels }));
else
    for iFile = 1:length(oldFile.datafiles)
        saved = datasetlabels(oldFile.datafiles{iFile}, fileparts(fileName));
        if isempty(saved), continue; end
        missing = ~ismember(labels, saved);
        if any(missing) % interpolated channels: eeg_interp puts the channels of the montage last
            saved = [ saved(~ismember(saved, labels)) labels ];
            if nChans < length(saved), saved = saved(~ismember(saved, labels(missing))); end % no location
        end
        nComp = min(length(saved), length(labels));
        res   = res && isequal(labels(1:nComp), saved(1:nComp));
    end
end

% channel labels of a dataset, also when it was moved with the measure file
% -------------------------------------------------------------------------
function labels = datasetlabels(dataFile, folder)
persistent allKeys allLabels; % read each dataset header once
labels = {};
if ~exist(dataFile, 'file'), dataFile = fullfile(folder, regexp(dataFile, '[^/\\]+$', 'match', 'once')); end
if ~exist(dataFile, 'file')
    warning('std_checklabels: cannot check the channels of a file saved by an older version, dataset %s not found.', dataFile);
    return;
end
fileInfo = dir(dataFile);
fileKey  = sprintf('%s|%d|%.10f', dataFile, fileInfo.bytes, fileInfo.datenum);
pos      = find(strcmp(fileKey, allKeys), 1);
if isempty(pos)
    tmpEEG = pop_loadset('filename', dataFile, 'loadmode', 'info', 'verbose', 'off');
    if ~isempty(tmpEEG.chanlocs), labels = { tmpEEG.chanlocs.labels }; end
    allKeys{end+1}   = fileKey;
    allLabels{end+1} = labels;
else
    labels = allLabels{pos};
end
