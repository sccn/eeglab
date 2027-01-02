% BIOSIG2EEGLAB - convert BIOSIG structure to EEGLAB structure
%
% Usage:
%   >> OUTEEG = pop_biosig2eeglab(hdr, data, interval);
%
% Inputs:
%   hdr   - BIOSIG header
%   data  - BIOSIG data array
%
% Optional input:
%   interval - BIOSIG does not remove event which are outside of
%              the data range when importing data range subsets. This 
%              parameter helps fix this problem.
%
% Outputs:
%   OUTEEG   - EEGLAB data structure
%
% Author: Arnaud Delorme, SCCN, INC, UCSD, Oct. 29, 2009-
%
% Note: BIOSIG toolbox must be installed. Download BIOSIG at 
%       http://biosig.sourceforge.net
%       Contact a.schloegl@ieee.org for troubleshooting using BIOSIG.

% Copyright (C) 2003 Arnaud Delorme, SCCN, INC, UCSD, arno@salk.edu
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

function EEG = biosig2eeglab(dat, DAT, interval, channels, importevent, importannot)

if nargin < 2
    help biosig2eeglab;
    return;
end
if nargin < 3
    interval = [];
end
if nargin < 4
    channels = [];
end
if nargin < 5
    importevent = 0;
end
if nargin < 6
    importannot = 0;
end

% import data
% -----------
if abs(dat.NS - size(DAT,1)) > 1
    DAT = DAT';
end
EEG = eeg_emptyset;

% convert to seconds for sread
% ----------------------------
if ~isempty(channels)
    % File indices count Status but exclude annotation channels.
    fileChans = 1:dat.NS;
    if isfield(dat, 'EDF') && isfield(dat.EDF, 'Annotations')
        fileChans(dat.EDF.Annotations) = [];
    end
    if any(channels < 1 | channels > length(fileChans))
        error('channels must be 1-based indices into the recording');
    end
    channels = fileChans(channels);
end
if ~isfield(dat, 'InChanSelect') && max(dat.InChanSelect) > size(DAT,1)
    dat.InChanSelect = [1:size(DAT,1)];
end
EEG.nbchan          = length(dat.InChanSelect); %= size(DAT,1);
EEG.srate           = dat.SampleRate(1);
if isa(DAT, 'single')
    EEG.data            = DAT(dat.InChanSelect,:);  %DAT
else
    EEG.data            = DAT;  %DAT
end
clear DAT;
rowChans = dat.InChanSelect(:)';
% try  % why would you do the following???????  JO
%     EEG.data            = EEG.data';
% catch,
%     pack;
%     EEG.data            = EEG.data';
% end;    
EEG.setname 		= sprintf('%s file', dat.TYPE);
EEG.comments        = [ 'Original file: ' dat.FileName ];
EEG.xmin            = 0;
nepoch              = dat.NRec;
EEG.trials   = nepoch;
EEG.pnts     = size(EEG.data,2)/nepoch;

if isfield(dat,'T0')
    EEG.etc.T0 = dat.T0; % added sjo
end

if isfield(dat, 'Label') && ~isempty(dat.Label)
    if ischar(dat.Label)
        EEG.chanlocs = struct('labels', cellstr(char(dat.Label(dat.InChanSelect)))); % 5/8/2104 insert (dat.InChanSelect) Ramon
    else
        % EEG.chanlocs = struct('labels', dat.Label(1:min(length(dat.Label), size(EEG.data,1))));
        EEG.chanlocs = struct('labels', dat.Label(dat.InChanSelect)); % sjo added 120907 to avoid error below % 5/8/2104 insert (dat.InChanSelect) Ramon
    end
    if length(EEG.chanlocs) > EEG.nbchan, EEG.chanlocs = EEG.chanlocs(1:EEG.nbchan); end
    
    % check BIOSEMI channel types
    if strcmpi(dat.TYPE, 'BDF')
        bdftype = { 'EXG1'  'EXG2'  'EXG3'  'EXG4'  'EXG5'  'EXG6'  'EXG7'  'EXG8'  'GSR1'  'GSR2'  'Erg1'  'Erg2'  'Resp'  'Plet'  'Temp';
                    'MISC'  'MISC'  'MISC'  'MISC'  'MISC'  'MISC'  'MISC'  'MISC'  'GSR'   'GSR'   'MISC'  'MISC'  'RESP'  'PPG'   'TEMP' };
        for iChan = 1:length(EEG.chanlocs)
            matchChan = strmatch(EEG.chanlocs(iChan).labels, bdftype(1,:), 'exact');
            if ~isempty(matchChan)
                EEG.chanlocs(iChan).type = bdftype{2,matchChan};
            else
                EEG.chanlocs(iChan).type = 'EEG';
            end
        end
    end
end
EEG = eeg_checkset(EEG);

% extract events % this part I totally revamped to work...  JO
% --------------
EEG.event = [];

% startval = mode(EEG.data(end,:)); % my code
% for p = 2:size(EEG.data,2)-1
%     [codeout] = code(EEG.data(end,p));
%     if EEG.data(end,p) > EEG.data(end,p-1) & EEG.data(end,p) >= EEG.data(end,p+1)
%         EEG.event(end+1).latency =  p;
%         EEG.event(end).type = bitand(double(EEG.data(end,p)-startval),255);
%     end
% end

% lastout = mod(EEG.data(end,1),256);newevs = []; % andrey's code 8 bits
% codeout = mod(EEG.data(end,2),256);
% for p = 2:size(EEG.data,2)-1
%     nextcode = mod(EEG.data(end,p+1),256);
%     if codeout > lastout & codeout >= nextcode
%         newevs = [newevs codeout];
%         EEG.event(end+1).latency =  p;
%         EEG.event(end).type = codeout;
%     end
%     lastout = codeout;
%     codeout = nextcode;
% end

%lastout = mod(EEG.data(end,1),256*256);newevs = []; % andrey's code 16 bits
%codeout = mod(EEG.data(end,2),256*256);
%for p = 2:size(EEG.data,2)-1
%    nextcode = mod(EEG.data(end,p+1),256*256);
%    if (codeout > lastout) & (codeout >= nextcode)
%        newevs = [newevs codeout];
%        EEG.event(end+1).latency =  p;
%        EEG.event(end).type = codeout;
%    end
%    lastout = codeout;
%    codeout = nextcode;
%end

% if strcmp(dat.TYPE,'EDF') % sjo added 120907
%     disp('filetype EDF does not support events');
%     importevent = 0;
% end

[epochFirst, epochLast] = bdfnewepochs(dat);
if importevent
    if isfield(dat, 'BDF')
        if isempty(channels) && dat.BDF.Status.Channel <= size(EEG.data,1)
            EEG.data(dat.BDF.Status.Channel,:) = [];
        end
        EEG.nbchan = size(EEG.data,1);
        if isempty(channels) && ~isempty(EEG.chanlocs) && dat.BDF.Status.Channel <= length(EEG.chanlocs)
            EEG.chanlocs(dat.BDF.Status.Channel,:) = [];
        end
    elseif isempty(dat.EVENT.POS)
        %Modifieded by Andrey (Aug.5,2008) to detect all non-zero codes: 
        lastLabel = '';
        if ~isempty(EEG.chanlocs), lastLabel = EEG.chanlocs(end).labels; end
        if isempty(EEG.data) || ~islasteventchan(lastLabel, EEG.data(end, :))
            disp('The last channel is kept as a data channel (its label does not name a trigger channel, or it holds too many values)');
            disp('To extract events from it, use menu File > Import Event Info > From data channel');
        else
            disp('Extracting events from last channel...');
            thiscode = 0;
            for p = 1:size(EEG.data,2)*size(EEG.data,3)-1
                prevcode = thiscode;
                thiscode = mod(EEG.data(end,p),256*256);   % andrey's code - 16 bits 
                if (thiscode ~= 0) && (thiscode~=prevcode) 
                    EEG.event(end+1).latency =  p;
                    EEG.event(end).type = thiscode;
                end
            end
            EEG.data(end,:) = [];
            rowChans(end) = [];
            EEG.chanlocs(end) = [];
        end
        % recreate the epoch field if necessary
        % -------------------------------------
        if EEG.trials > 1
            for i = 1:length(EEG.event)
                EEG.event(i).epoch = ceil(EEG.event(i).latency/EEG.pnts);
            end
        end
        if length(EEG.event) > 100000
            disp('More than 100000 events detected. This is too much for EEGLAB to handle (and likely an issue with importing the data), removing event structure')
            EEG.event = [];
        else
            EEG = eeg_checkset(EEG, 'eventconsistency');
        end
    end

    if ~isempty(dat.EVENT.POS)    
        if isfield(dat, 'out') % Alois fix for event interval does not work
            if isfield(dat.out, 'EVENT')
                dat.EVENT = dat.out.EVENT;
            end
        end
        if ~isempty(epochFirst)
            dat.EVENT = rmnewepochtriggers(dat, epochFirst, epochLast);
        end
        EEG.event = biosig2eeglabevent(dat.EVENT, interval, importannot);

        % recreate the epoch field if necessary
        % -------------------------------------
        if EEG.trials > 1
            for i = 1:length(EEG.event)
                EEG.event(i).epoch = ceil(EEG.event(i).latency/EEG.pnts);
            end
        end

        EEG = eeg_checkset(EEG, 'eventconsistency');
    elseif isempty(EEG.event) 
        disp('Warning: no event found. Events might be embedded in a data channel.');
        disp('         To extract events, use menu File > Import Event Info > From data channel');
    end

    % import annotations
    if importannot && isfield(dat, 'EDF') && isfield(dat.EDF, 'Annotations') && ~isempty(dat.EDF.Annotations) ...
            && all(ismember(cellstr(dat.Label(dat.EDF.Annotations)), { 'EDF Annotations' 'BDF Annotations' }))
        EEG = annotationevents(EEG, dat, interval);
    end
end

% boundary events at the gaps of discontinuous EDF+D and BDF+D files
% -------------------------------------------------------------------
if EEG.trials == 1 && isfield(dat, 'EDF') && isfield(dat.EDF, 'Annotations') && ~isempty(dat.EDF.Annotations) ...
        && isfield(dat, 'reserved1') && ischar(dat.reserved1) && any(strncmp(dat.reserved1, { 'EDF+D' 'BDF+D' }, 5))
    EEG = gapboundaries(EEG, dat, interval);
end

if EEG.trials == 1 && ~isempty(epochFirst)
    EEG = newepochboundaries(EEG, epochFirst, interval);
end

% Read events before selecting signals. BIOSIG may already have dropped Status.
if ~isempty(channels)
    [found, rows] = ismember(channels, rowChans);
    rows = rows(found);
    if isempty(rows), error('No signal channels remain after removing the event channel'); end
    EEG.data = EEG.data(rows,:,:);
    EEG.nbchan = length(rows);
    if ~isempty(EEG.chanlocs), EEG.chanlocs = EEG.chanlocs(rows); end
end

% convert data to single if necessary
% -----------------------------------
EEG = eeg_checkset(EEG,'makeur');   % Make EEG.urevent field
EEG = eeg_checkset(EEG);

% Runs of BioSemi Status bit 16 in the whole file, excluding the initial run
% --------------------------------------------------------------------------
function [first, last] = bdfnewepochs(dat)
first = [];
last  = [];
if ~isfield(dat, 'BDF') || ~isfield(dat.BDF, 'ANNONS') || isempty(dat.BDF.ANNONS), return; end
newEpoch = bitand(double(dat.BDF.ANNONS(:)'), 2^16) > 0;
edges = diff([0 newEpoch 0]);
first = find(edges > 0);
last  = find(edges < 0) - 1;
last(first == 1)  = [];
first(first == 1) = [];

% BIOSIG mode 4 zeros the trigger code while bit 16 is high. Keep a rise
% across the run or from its last sample, even if the code fell during it.
% -------------------------------------------------------------------------
function events = rmnewepochtriggers(dat, first, last)
events = dat.EVENT;
status = dat.BDF.ANNONS;
remove = false(size(events.POS));
for iRun = find(last < numel(status))
    pos = last(iRun) + 1;
    code = bitand(status(pos), 2^16-1);
    if code <= bitand(status(first(iRun)-1), 2^16-1) && code <= bitand(status(pos-1), 2^16-1)
        remove = remove | (events.POS == pos & events.TYP == code);
    end
end
if ~any(remove), return; end
fields = fieldnames(events);
for iField = 1:length(fields)
    if numel(events.(fields{iField})) == numel(remove)
        events.(fields{iField})(remove) = [];
    end
end

% Boundary just before each new BioSemi epoch in the data read
% ------------------------------------------------------------
function EEG = newepochboundaries(EEG, first, interval)
latency = first - 0.5;
if ~isempty(interval)
    latency = latency - interval(1) + 1;
end
latency = latency(latency > 1 & latency < EEG.pnts);
if isempty(latency), return; end
fprintf('Adding %d boundary event(s) at new BioSemi epochs\n', length(latency));
boundaryType = eeg_boundarytype(EEG);
for iEpoch = 1:length(latency)
    EEG.event(end+1).type   = boundaryType;
    EEG.event(end).latency  = latency(iEpoch);
    EEG.event(end).duration = NaN; % the pause length is unknown
end
EEG = eeg_checkset(EEG, 'eventconsistency');

% Boundary events at the gaps of a discontinuous (EDF+D or BDF+D) file
% --------------------------------------------------------------------
% BIOSIG joins the data records of these files. The first annotation of the
% first annotation channel of each record gives its start in seconds (EDF+
% specification, section 2.2.4, https://www.edfplus.info/specs/edfplus.html).
% These bytes are read here from the file: BIOSIG's HDR.EDFplus.ANNONS is
% read from a wrong offset in BDF+ files and is empty when the annotation
% channels are not next to each other. Where at least one sample is missing
% between two consecutive records, a boundary event is placed half a sample
% before the first sample of the second one, as eeg_eegrej does, and its
% duration is the missing time in samples (not rounded). Where a record
% starts one sample or more before the end of the one before it, the
% duration is NaN (a break of unknown length, as in pop_mergeset). A
% difference of less than one sample is not a gap: no sample is missing, and
% eeg_checkset removes a first boundary shorter than one sample.
function EEG = gapboundaries(EEG, dat, interval)

recDur  = dat.Dur(1);   % seconds per record
recPnts = dat.SPR(1);   % samples per record at the sampling rate of the data
anno    = annotationbytes(dat, dat.EDF.Annotations(1));
if isempty(anno), return; end
starts  = recordstarts(anno, recDur);
missing = diff(starts) - recDur; % seconds missing before records 2 to end
gaps    = find(abs(missing)*EEG.srate > 1 - 1e-6); % one sample, less the rounding of decimal time stamps
if isempty(gaps), return; end

latency  = gaps*recPnts + 0.5;
duration = missing(gaps)*EEG.srate;
duration(duration < 0) = NaN;
if ~isempty(interval) % data range read with the 'blockrange' option
    latency = latency - interval(1) + 1;
end
keep = find(latency > 1 & latency < EEG.pnts);
if isempty(keep), return; end
fprintf('%d gaps between the data records read from this %s file: a boundary event is added at each gap\n', length(keep), dat.reserved1(1:5));
boundaryType = eeg_boundarytype(EEG);
for iGap = keep
    EEG.event(end+1).type   = boundaryType;
    EEG.event(end).latency  = latency(iGap);
    EEG.event(end).duration = duration(iGap);
end
EEG = eeg_checkset(EEG, 'eventconsistency');

% Bytes of one annotation channel, one column per data record
% -----------------------------------------------------------
function anno = annotationbytes(dat, iAnno)
anno   = [];
nBytes = dat.AS.bi(iAnno+1) - dat.AS.bi(iAnno); % bytes of this channel in a record
fid    = fopen(fullfile(dat.FILE.Path, [ dat.FILE.Name '.' dat.FILE.Ext ]), 'r');
if fid == -1, fid = fopen(dat.FileName, 'r'); end
if fid == -1, return; end
fseek(fid, dat.HeadLen + dat.AS.bi(iAnno), 'bof');
anno = fread(fid, [nBytes Inf], [ int2str(nBytes) '*uchar=>char' ], dat.AS.bpb - nBytes);
fclose(fid);

% Start of each data record in seconds, from its time-stamp annotation
% --------------------------------------------------------------------
function starts = recordstarts(anno, recDur)
starts = zeros(1, size(anno,2));
for iRec = 1:size(anno,2)
    stamp = sscanf(strtok(anno(:,iRec)', char([20 21 0])), '%f', 1);
    if ~isempty(stamp)
        starts(iRec) = stamp;
    elseif iRec > 1 % no time stamp: the record follows the one before it
        starts(iRec) = starts(iRec-1) + recDur;
    end
end

% Events from the annotations of an EDF+ or BDF+ file
% ---------------------------------------------------
% Each annotation channel of each data record holds time-stamped annotation
% lists (EDF+ specification, sections 2.2.2 to 2.2.4,
% https://www.edfplus.info/specs/edfplus.html):
%   +onset[<21>duration]<20>text<20>...<20><0>
% with the onset and the duration in seconds and the text in UTF-8. The list
% that time-stamps a record has an empty first text. The bytes are read from
% the file, as for the boundary events above.
% - An onset is counted from the start of the first record, and the first
%   sample has latency 1: latency = (onset - start)*srate + 1.
% - In a file with gaps (EDF+D, BDF+D), whose records BIOSIG joins, an onset
%   is counted from the start of the record that holds its time. One that
%   falls in a gap or after the last record goes to the first sample after
%   that record. A duration ends by the same rule, so it counts the samples
%   that are in the data.
% - The duration is optional (0 when it is not given).
% - With the 'blockrange' option, latencies are counted from the first
%   sample read. Annotations outside the data read are left out.
function EEG = annotationevents(EEG, dat, interval)

recDur  = dat.Dur(1);   % seconds per record
recPnts = dat.SPR(1);   % samples per record at the sampling rate of the data
anno    = annotationbytes(dat, dat.EDF.Annotations(1));
if isempty(anno), return; end
starts  = recordstarts(anno, recDur);
gapped  = isfield(dat, 'reserved1') && ischar(dat.reserved1) && any(strncmp(dat.reserved1, { 'EDF+D' 'BDF+D' }, 5)) ...
          && any(abs(diff(starts) - recDur)*EEG.srate > 1 - 1e-6);
offset  = 0;
if ~isempty(interval), offset = interval(1) - 1; end % data range read with the 'blockrange' option

nEvents = length(EEG.event);
for iChan = dat.EDF.Annotations(:)'
    if iChan ~= dat.EDF.Annotations(1), anno = annotationbytes(dat, iChan); end
    for iRec = 1:size(anno,2)
        lists = splitbytes(anno(:,iRec)', 0);
        for iList = 1:length(lists)
            texts  = splitbytes(lists{iList}, 20);
            timing = splitbytes(texts{1}, 21);
            onset  = str2double(timing{1});
            if isnan(onset), continue; end
            duration = 0;
            if length(timing) > 1 && ~isnan(str2double(timing{2})), duration = str2double(timing{2}); end
            latency = onsetlatency(onset, starts, recDur, recPnts, EEG.srate, gapped);
            if gapped
                 duration = onsetlatency(onset + duration, starts, recDur, recPnts, EEG.srate, gapped) - latency;
            else duration = duration*EEG.srate;
            end
            latency = latency - offset;
            if latency < 1 || latency >= EEG.pnts + 1, continue; end
            for iText = 2:length(texts)
                if isempty(texts{iText}), continue; end
                EEG.event(end+1).type   = native2unicode(uint8(texts{iText}), 'UTF-8');
                EEG.event(end).latency  = latency;
                EEG.event(end).duration = min(duration, EEG.pnts + 1 - latency);
            end
        end
    end
end
if length(EEG.event) > nEvents
    EEG = eeg_checkset(EEG, 'eventconsistency');
end

% Latency (counted from 1) of an onset in seconds, in records that are joined
% ---------------------------------------------------------------------------
function latency = onsetlatency(onset, starts, recDur, recPnts, srate, gapped)
if ~gapped
    latency = (onset - starts(1))*srate + 1;
    return;
end
[sorted, order] = sort(starts); % records are not always stored in the order of their time stamps
place = find(sorted <= onset, 1, 'last');
if isempty(place)
    latency = 0; % before the first record
    return;
end
iRec   = order(place) - 1; % records before it in the file
inside = onset - sorted(place);
if inside >= recDur
     latency = (iRec + 1)*recPnts + 1;
else latency = iRec*recPnts + inside*srate + 1;
end

% Split a row of characters at one byte value, keeping empty parts
% ----------------------------------------------------------------
function parts = splitbytes(str, value)
pos   = [ 0 find(double(str) == value) length(str)+1 ];
parts = cell(1, length(pos)-1);
for iPart = 1:length(parts)
    parts{iPart} = str(pos(iPart)+1:pos(iPart+1)-1);
end

% ISLASTEVENTCHAN - true when the last channel of a file is taken for a
% trigger channel. Both conditions are required, so that a channel is not
% turned into events and removed on its values alone (a sine wave sampled
% at 4 points per cycle holds 3 values). When in doubt the channel stays
% data, and pop_chanevent extracts its events:
% 1. the label names a trigger channel: it contains 'status', 'trig',
%    'event' or 'marker', or starts with 'sti' (upper or lower case), and
%    does not start with 'EEG ' (the EDF label of an EEG signal);
% 2. the channel holds few different values: 20 at most in its first 100
%    samples and 1000 at most overall.
% The same function is in EEGPrep (edf_bdf.py, _is_last_event_channel).
function res = islasteventchan(label, values)
res = false;
label = lower(char(label));
if strncmp(label, 'eeg ', 4), return; end
if isempty(regexp(label, 'status|trig|event|marker|^sti', 'once')), return; end
if length(unique(values(1:min(100, end)))) > 20, return; end
if length(unique(values)) > 1000, return; end
res = true;
