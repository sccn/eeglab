% STD_SPEC - Returns the data or ICA component spectra for a dataset. Updates the EEG structure 
%              in the Matlab environment and in the .set file as well. Saves the spectra 
%              in a file.
% Usage:    
%           >> [spec freqs] = std_spec(EEG, 'key', 'val', ...);
%
%              Computes the mean spectra of the data channels or activities of specified 
%              components of the supplied dataset. The spectra are saved in a Matlab file. 
%              If such a file already exists, loads the spectral information from this file.  
%              Options (below) specify which components to use, and the desired frequency 
%              range. There is also an option to specify other SPECTOPO input variables 
%              (see >> help spectopo for details).
%
% Inputs:
%   EEG - a loaded epoched EEG dataset structure. 
%
% Optional inputs:
%   'components' - [numeric vector] components of the EEG structure for which 
%                  activation spectrum will be computed. Note that because 
%                  computation of ERP is so fast, all components spectrum are
%                  computed and saved. Only selected component 
%                  are returned by the function to Matlab
%                  {default|[] -> all}
%   'channels'   - [cell array] channels of the EEG structure for which 
%                  activation spectrum will be computed. Note that because 
%                  computation of ERP is so fast, all channels spectrum are
%                  computed and saved. Only selected channels 
%                  are returned by the function to Matlab
%                  {default|[] -> none}
%   'recompute'  - ['on'|'off'] force recomputing ERP file even if it is 
%                  already on disk.
%   'trialindices' - [cell array] indices of trials for each dataset.
%                  Default is all trials.
%   'recompute'  - ['on'|'off'] force recomputing data file even if it is 
%                  already on disk.
%   'rmcomps'    - [integer array] remove artifactual components (this entry
%                  is ignored when plotting components). This entry contains 
%                  the indices of the components to be removed. Default is none.
%   'interp'     - [struct] channel location structure containing electrode
%                  to interpolate ((this entry is ignored when plotting 
%                  components). Default is no interpolation.
%   'output'     - ['power'|'fft'] default is 'power'. With 'specmode' set
%                  to 'fft', 'fft' saves each trial's complex Fourier
%                  coefficients and ignores 'logtrials'. STUDY functions
%                  convert each trial to power and return 10*log10 of the
%                  mean power across trials, as for 'output' set to 'power'
%                  with 'logtrials' off. Use STD_READFILE for complex values.
%   'fileout'    - [string] name of the file to save on disk. The default
%                  is the same name (with a different extension) as the 
%                  dataset given as input.
%   'savetrials' - ['on'|'off'] return and save individual trials for 'psd',
%                  'pmtm' and 'pburg'. Default is 'off'. The 'fft' mode
%                  retains individual trials with either setting.
%
% spectrum specific optional inputs:
%   'specmode'   - ['psd'|'fft'|'pburg'|'pmtm'|'ft_freqanalysis']
%                  'psd' (default) uses SPECTOPO. 'fft' takes the FFT of each
%                  epoch. See Spectrum units below. For continuous data,
%                  see 'epochlim' and 'epochrecur'. The experimental modes
%                  'pmtm' (multitaper) and 'pburg' (Burg) require the Signal
%                  Processing Toolbox. 'ft_freqanalysis' uses FieldTrip.
%   'epochlim'   - [min max] for FFT on continuous data, extract data
%                  epochs with specific epoch limits in seconds (see also
%                  'epochrecur' below). Default is [0 1].
%   'epochrecur' - [float] for FFT on continuous data, set the automatic
%                  epoch extraction recurrence interval (default is 0.5 second).
%   'timerange'  - [min max] use data within a specific time range before 
%                  computing the data spectrum. For instance, for evoked 
%                  data trials, it is recommended to use the baseline time 
%                  period.
%   'logtrials'  - ['on'|'off'] compute single-trial log transform before
%                  averaging them. Default is 'off' for 'psd' specmode and
%                  'on' for 'fft' specmode. Ignored for 'output' set to 'fft'.
%   'continuous' - ['on'|'off'] force epoch data to be treated as
%                  continuous so small data epochs can be extracted for the
%                  'fft' specmode option. Default is 'off'. Windows inherit
%                  their source trial's metadata. Use 'recompute', 'on' to
%                  correct labels in previously saved spectra.
%   'freqrange'  - [minhz maxhz] frequency range (in Hz) within which to 
%                  return the spectrum {default|[]: [0 sample rate/2]}.
%                  Note that this does not affect the spectrum computed on
%                  disk, only the data returned by this function as output.
%   'nw'         - [integer] number of tapers for the 'pmtm' spectral
%                  method. Default is 4.
%   'burgorder'  - [integet] order for the Burg spectral method.
%   'ft_method'  - [string] FieldTrip method for 'ft_freqanalysis'.
%                  FOOOF requires 'mtmfft' (default).
%   'ft_output'  - [string] spectrum to save for 'ft_freqanalysis'.
%                  Default is 'pow' (measured power). See FOOOF outputs below.
%
% Spectrum units:
%   'psd' uses SPECTOPO. With PWELCH, it estimates power spectral density
%   in microvolt^2/Hz for data in microvolts, as do 'pmtm' and 'pburg'.
%   Without PWELCH, SPECTOPO uses SPEC, which omits the zero frequency
%   bin and does not normalize power per Hz. STUDY plots show these
%   spectra in dB without a per-Hz unit.
%   'fft' detrends each epoch, applies a Hamming window w and computes the
%   squared FFT magnitude without normalizing for window power or sampling
%   rate. STUDY plots label this power in microvolt^2. Compare 'fft' values
%   only across data with the same epoch length and sampling rate.
%
%   For the same detrended samples, window, FFT length and averaging, 'fft'
%   exceeds the one-sided Welch density at interior bins by
%   10*log10(srate*sum(w.^2)/2) dB. For one-second Hamming windows this is
%   35.1 dB at 128 Hz, 47.2 dB at 512 Hz and 53.0 dB at 1000 Hz. The default
%   modes can also differ in window length, detrending and log averaging.
%
% FOOOF outputs ('specmode' set to 'ft_freqanalysis'):
%   FOOOF (Donoghue et al., 2020, Nature Neuroscience) models the spectrum
%   as an aperiodic background (the 1/f trend) times spectral peaks.
%   STD_SPEC uses FT_FREQANALYSIS (Fieldtrip-lite plugin) to fit each trial
%   of each channel or component separately. It saves values on a linear
%   scale. STUDY plots convert the trial mean to dB.
%
%   'fooof'               - full fitted model (background times peaks).
%   'fooof_aperiodic'     - fitted background only.
%   'fooof_peaks'         - fitted peaks only, 'fooof' divided by
%                           'fooof_aperiodic' before interpolation.
%                           A ratio of 1 means no peak.
%   'fooof_aperiodic-pow' - measured power minus the fitted background.
%                           This difference can be negative and has no
%                           valid dB scale. For STUDY plots, use the
%                           ratio below.
%   'fooof_aperiodic/pow' - measured power divided by the fitted background.
%                           A ratio of 1 (0 dB) means power equals the
%                           background.
%
%   By default, FieldTrip skips frequencies less than 2 Hz away from 50,
%   100 or 150 Hz when fitting the model. It linearly interpolates 'fooof',
%   'fooof_aperiodic' and 'fooof_peaks' across each gap. The difference
%   and ratio above use the interpolated background there.
%   For 60 Hz line noise, pass this option to STD_SPEC or include it in
%   'specparams' for STD_PRECOMP:
%     'ft_freqanalysis_opt', {'fooof', struct('power_line', '60')}
%   Use 'inf' instead of '60' to disable the line noise exclusions.
%
%   'fractal' and 'original' are IRASA outputs and require 'ft_method'
%   set to 'irasa'.
%
% Example: fitted aperiodic background for all channels in a STUDY
%   >> [STUDY, ALLEEG] = std_precomp(STUDY, ALLEEG, {}, 'savetrials', 'on', ...
%          'recompute', 'on', 'spec', 'on', 'specparams', ...
%          {'specmode', 'ft_freqanalysis', 'ft_output', 'fooof_aperiodic'});
%   From Study > Precompute channel measures, check "Power spectrum" and
%   click "..." next to it. Set "Spectral method" to ft_freqanalysis and
%   "Output for ft_freqanalysis" to fooof_aperiodic.
%
% Changes between EEGLAB 13 and later EEGLAB versions:
% For the 'specmode' option 'fft', EEGLAB 14 and later version detrend the 
% data and apply hamming taper to it. EEGLAB 13 and earlier remove the 
% baseline from the data and apply a hamming taper but only for continuous data.
%
% Other optional spectral parameters:
%   All optional parameters to the spectopo function may be provided to this 
%   function as well (requires the 'specmode' option above to be set to
%   'psd').
%
% Outputs:
%   spec      - channel or component spectra on the same scale as saved.
%               With 'output' set to 'power', 'psd' and 'fft' return linear
%               values for 'logtrials' set to 'off' and 10*log10 of each
%               trial's power for 'on'. With 'logtrials' on, 'psd' returns
%               the mean of the logged trials unless 'savetrials' is on.
%               The default for 'logtrials' is 'off' for 'psd' and 'on' for
%               'fft'. 'pmtm' and 'pburg' return linear densities
%               and do not support 'logtrials' set to 'on'. For STUDY plots,
%               STD_READDATA converts linear values to dB after averaging.
%   freqs     - a vector of frequencies at which the spectra have been computed. 
%
% Files output or overwritten for ICA: 
%               [dataset_filename].icaspec,   % raw spectrum of ICA components
% Files output or overwritten for data: 
%               [dataset_filename].datspec, 
% 
% See also: FT_FREQANALYSIS, SPECTOPO, STD_ERP, STD_ERSP, STD_MAP, STD_PRECLUST
%
% Authors: Arnaud Delorme, SCCN, INC, UCSD, January, 2005

% Defunct:      0 -> if frequency range is different from saved spectra, ask via a 
%                    pop-up window whether to keep existing spectra or to overwrite them. 

% Copyright (C) Arnaud Delorme, SCCN, INC, UCSD, October 11, 2004, arno@sccn.ucsd.edu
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

function [X, f, overwrt] = std_spec(EEG, varargin)

overwrt = 1; % deprecated
if nargin < 1
    help std_spec;
    return;
end

% decode inputs
% -------------
if ~isempty(varargin) 
    if ~ischar(varargin{1})
        varargin = { varargin{:} [] [] };
        if all(varargin{1} > 0) 
            options = { 'components' varargin{1} 'freqrange' varargin{2} };
        else
            options = { 'channels' -varargin{1} 'freqrange' varargin{2} };
        end
    else
        options = varargin;
    end
else
    options = varargin;
end

[g, spec_opt] = finputcheck(options, { 'components' 'integer' []         [];
                                      'channels'   'cell'    {}         {};
                                      'timerange'  'float'   []         [];
                                      'specmode'   'string'  {'fft','psd','pmtm','pburg','fft','psd','pmtm','pburg' 'ft_freqanalysis'} 'psd';
                                      'ft_method'  'string'  {'mtmfft', 'mtmconvol', 'wavelet', 'mvar', 'superlet', 'irasa', 'hilbert'} 'mtmfft';
                                      'ft_output'  'string'  {'pow','fractal','original','fooof','fooof_aperiodic','fooof_aperiodic-pow', 'fooof_aperiodic/pow', 'fooof_peaks'} 'pow';
                                      'ft_freqanalysis_opt' 'cell'      {}    {};
                                      'recompute'  'string'  { 'on','off' } 'off';
                                      'savetrials' 'string'  { 'on','off' } 'off';
                                      'continuous' 'string'  { 'on','off' } 'off';
                                      'logtrials'  'string'  { 'on','off' 'notset' } 'notset';
                                      'output'     'string'  { 'power','fft' } 'power';
                                      'savefile'   'string'  { 'on','off' } 'on';
                                      'epochlim'   'real'    []         [0 1];
                                      'trialindices' { 'integer','cell' } []         [];
                                      'epochrecur' 'real'    []         0.5;
                                      'rmcomps'    'cell'    []         {};
                                      'nw'         'float'   []         4;
                                      'fileout'    'string'  []         '';
                                      'trialinfo'  'struct'  []         struct([]);
                                      'burgorder'  'integer' []         20;
                                      'interp'     'struct'  { }        struct([]);
                                      'nfft'       'integer' []         [];
                                      'freqrange'  'real'    []         [] }, 'std_spec', 'ignore');
if ischar(g), error(g); end
if isempty(g.trialindices), g.trialindices = cell(1, length(EEG)); end
if ~iscell(g.trialindices), g.trialindices = { g.trialindices }; end
if ~strcmpi(g.specmode, 'fft') && strcmpi(g.output, 'ftt'), error('FFT option only valid when computing FFT'); end
if isfield(EEG,'icaweights')
   numc = size(EEG(1).icaweights,1);
else
   error('EEG.icaweights not found');
end
if isempty(g.components)
    g.components = 1:numc;
end

EEG_etc = [];

% filename 
% --------
if isempty(g.fileout), g.fileout = fullfile(EEG(1).filepath, EEG(1).filename(1:end-4)); end
if ~isempty(g.channels)
    filename = [ g.fileout '.datspec'];
    prefix = 'chan';
    reqRows = g.channels;
    if ~isempty(g.interp)
        allRows = { g.interp.labels };
    elseif ~isempty(EEG(1).chanlocs)
        tmpchanlocs = EEG(1).chanlocs;
        allRows = { tmpchanlocs.labels };
    else
        allRows = g.channels;
    end
else    
    filename = [ g.fileout '.icaspec'];
    prefix = 'comp';
    reqRows = g.components;
    allRows = 1:size(EEG(1).icaweights, 1);
end

% SPEC information found in datasets
% ---------------------------------
stampOpts = { g, spec_opt };
if exist(filename, 'file') && strcmpi(g.recompute, 'off')
    [okStamp, msgStamp] = std_checkstamp(filename, EEG, reqRows, stampOpts);
    if strcmpi(g.savefile, 'on'), labels = 'update'; else labels = {}; end % {}: only count the trials, write nothing
    if okStamp && ~isempty(g.trialinfo) && ~std_checktrialinfo(filename, g.trialinfo, labels)
        okStamp = false; msgStamp = 'trialinfo';
    end
    if ~okStamp
        fprintf('Recomputing "%s" (%s changed)\n', filename, msgStamp);
    elseif ~std_fixfftfreqs(filename, EEG) % also corrects legacy FFT frequency labels
        fprintf('Cannot identify the frequencies of FFT spectrum file "%s", recomputing it\n', filename);
    else
        fprintf('File "%s" found on disk, no need to recompute\n', filename);
        if nargout > 0
            fileData = load('-mat', filename);
            if iscell(reqRows), [~, retRows] = ismember(lower(reqRows), lower(fileData.labels)); else retRows = reqRows; end
            X = cell(length(retRows), 1);
            for k = 1:length(retRows)
                X{k} = reshape(fileData.([ prefix int2str(retRows(k)) ]), 1, length(fileData.freqs), []);
            end
            X = cat(1, X{:});
            [X, f] = selectfreqs(X, fileData.freqs, g.freqrange);
        end
        return;
    end
end
[EEG.icaact] = deal([]); % old activations may not match the data and weights: computed again
if strcmpi(g.savefile, 'on')
    datastamp = std_datastamp(filename, EEG, allRows, stampOpts);
end
if isempty(g.rmcomps), g.rmcomps = cell(1,length(EEG)); end

% No SPEC information found
% -------------------------
epoched = any([EEG.trials] > 1);
readTrials = g.trialindices;
if epoched && strcmpi(g.continuous, 'on')
    % eeg_getdatact treats a single trial in a later dataset as continuous. Select it below.
    for iEEG = 2:numel(EEG)
        if isscalar(readTrials{iEEG})
            readTrials{iEEG} = [];
        end
    end
end
if isempty(g.channels)
    [X,boundaries]  = eeg_getdatact(EEG, 'component', 1:size(EEG(1).icaweights,1), 'trialindices', readTrials );
else 
    [X,boundaries]  = eeg_getdatact(EEG, 'trialindices', readTrials, 'rmcomps', g.rmcomps, 'interp', g.interp);
end
if ~isempty(boundaries) && boundaries(end) ~= size(X,2), boundaries = [boundaries size(X,2)]; end
 
% get specific time range for epoched and continuous data
% -------------------------------------------------------
oritrials = EEG.trials;
if ~isempty(g.timerange) 
    if oritrials > 1
        timebef  = find(EEG(1).times >= g.timerange(1) & EEG(1).times < g.timerange(2) );
        X        = X(:,timebef,:);
        EEG(1).pnts = length(timebef);
    else
        disp('warning: ''timerange'' option cannot be used with continuous data');
    end
end

% extract epochs if necessary
% ---------------------------
trialRows = []; % element of g.trialinfo that gives the labels of each window
if ~epoched || strcmpi(g.continuous, 'on')
    epochCount  = 1;
    sampleCount = 1;
    for iEEG = 1:length(EEG)
        TMP = EEG(1);
        if epoched
            % eeg_getdatact keeps the original order for a full selection.
            selected = g.trialindices{iEEG};
            if isempty(selected) || numel(selected) == EEG(iEEG).trials
                selected = 1:EEG(iEEG).trials;
            end
            sourceRows = sum([EEG(1:iEEG-1).trials]) + selected;
            if isempty(readTrials{iEEG})
                TMP.data = X(:,:,epochCount-1+selected);
                epochCount = epochCount + EEG(iEEG).trials;
            else
                TMP.data = X(:,:,epochCount:epochCount+numel(selected)-1);
                epochCount = epochCount + numel(selected);
            end
        else
            TMP.data = X;
        end
        TMP.icaweights = [];
        TMP.icasphere  = [];
        TMP.icawinv    = [];
        TMP.icaact     = [];
        TMP.icachansind = [];
        TMP.trials = size(TMP.data,3);
        TMP.pnts   = size(TMP.data,2);
        TMP.event  = [];
        TMP.urevent  = [];
        TMP.epoch  = [];
        TMP.chanlocs = [];
        for index = 1:length(boundaries)
            TMP.event(index).type = 'boundary';
            TMP.event(index).latency = boundaries(index)+0.5; % back to event latency (eeg_getdatact removes 0.5)
            TMP.event(index).duration = 1; % below 1, eeg_checkset removes a boundary that is the first event
        end
        TMP = eeg_checkset(TMP);
        if epoched
            pointsPerEpoch = TMP.pnts;
            TMP = eeg_epoch2continuous(TMP);
        else
            % continuous data - need to re-extract data
            TMP = pop_select(TMP, 'point', [sampleCount:(sampleCount+EEG(iEEG).pnts-1)]);
            sampleCount = sampleCount+EEG(iEEG).pnts;
        end
        [TMP, triggers] = eeg_regepochs(TMP, g.epochrecur, g.epochlim);
        nWindows = size(TMP.data,3);
        if epoched
            % Match eeg_regepochs trigger latencies and epoch's sample rounding.
            first = floor(1 + g.epochrecur*(triggers-1)*TMP.srate) + round(g.epochlim(1)*TMP.srate);
            last = first + TMP.pnts - 1;
            source = ceil(first/pointsPerEpoch);
            bad = find(source < 1 | source > numel(selected) | source ~= ceil(last/pointsPerEpoch), 1);
            if ~isempty(bad)
                error('std_spec: dataset %d window %d does not belong to one source epoch.', iEEG, bad);
            end
            if numel(source) ~= nWindows
                error('std_spec: dataset %d has %d windows but %d source indices.', iEEG, nWindows, numel(source));
            end
        end
        if epoched && numel(g.trialinfo) ~= numel(EEG)
            trialRows(end+1:end+nWindows) = sourceRows(source);
        else
            trialRows(end+1:end+nWindows) = iEEG;
        end
        disp('Warning: continuous data, extracting 1-second epochs');
        if iEEG == 1
            XX = TMP.data;
        else
            XX(:,:,end+1:end+nWindows) = TMP.data;
        end
    end
    if ~isempty(g.trialinfo)
        g.trialinfo = g.trialinfo(trialRows);
    end
    X = XX;
    boundaries = []; % epochs spanning a boundary were removed by eeg_regepochs
end

% compute spectral decomposition
% ------------------------------
if strcmpi(g.logtrials, 'notset'), if strcmpi(g.specmode, 'fft'), g.logtrials = 'on'; else g.logtrials = 'off'; end; end
if strcmpi(g.logtrials, 'on'), datatype = 'SPECTRUMLOG'; else datatype = 'SPECTRUMABS'; end
if strcmpi(g.specmode, 'ft_freqanalysis')
    % convert data to Fieldtrip
    EEG      = EEG(1);
    EEG.data = X;
    EEG.trials = size(X,3);
    EEG.epoch = [];
    EEG.event = [];
    EEG      = eeg_checkset(EEG);
    data     = eeglab2fieldtrip(EEG(1), 'raw');
    
    cfg               = [];
    cfg               = struct(g.ft_freqanalysis_opt{:});
    %cfg.keeptrials = 'yes';
    if ~isfield(cfg, 'foilim'),    cfg.foilim = [1 data.fsample/2]; end
    if ~isfield(cfg, 'pad'),       cfg.pad = 4; end
    if ~isfield(cfg, 'tapsmofrq'), cfg.tapsmofrq = 2; end
    if ~isfield(cfg, 'method'),    cfg.method = g.ft_method; end

    if isequal(g.ft_output, 'pow')
        cfg.keeptrials = 'yes';
        cfg.output = 'pow';
        spec = ft_freqanalysis(cfg, data);
        X = permute(spec.powspctrm, [2 3 1]);
    else
        % forcing single trial decomposition
        cfg.output = g.ft_output;
        data.trialinfo = [];
        data = rmfield(data, 'trialinfo');
        data.sampleinfo = [1 size(X,2) 1];
        datatmp = data;
        datatmp.time = datatmp.time(1);
        for iTrial = 1:length(data.trial)
            datatmp.trial = data.trial(iTrial);

            if isequal(g.ft_output, 'fooof_aperiodic-pow') || isequal(g.ft_output, 'fooof_aperiodic/pow')
                cfg.output        = 'fooof_aperiodic';
                fractal = ft_freqanalysis(cfg, datatmp);
                cfg.output        = 'pow';
                original = ft_freqanalysis(cfg, datatmp);
    
                cfg2 = [];
                cfg2.parameter  = 'powspctrm';
                cfg2.operation  = fastif(isequal(g.ft_output, 'fooof_aperiodic-pow'), 'x2-x1', 'x2./x1');
                spec = ft_math(cfg2, fractal, original);
            else
                spec = ft_freqanalysis(cfg, datatmp);
            end

            if iTrial == 1
                X = spec.powspctrm;
                X(:,:,length(data.trial)) = 0;
            else
                X(:,:,iTrial) = spec.powspctrm;
            end
        end
    end
    f = spec.freq;

elseif strcmpi(g.specmode, 'psd')
    if strcmpi(g.savetrials, 'on') || strcmpi(g.logtrials, 'on')
        if all([ EEG.trials] == 1) || strcmpi(g.continuous, 'on')
            if isequal(g.epochlim, [0 1])
                fprintf('Spectopo(psd): randomly extracted epochs are only 1 seconds. PSD is better suited for longer epochs.\n');
            end
        end
        fprintf('Computing spectopo (psd) across trials: ');
        for iTrial = 1:size(X,3)
            [tmp, f] = spectopo(X(:,:,iTrial), size(X,2), EEG(1).srate, 'plot', 'off', 'boundaries', boundaries, 'nfft', g.nfft, 'verbose', 'off', spec_opt{:});
            if iTrial == 1
                XX = zeros(size(tmp,1), size(tmp,2), size(X,3));
            end
            XX(:,:,iTrial) = tmp;
            %if iTrial == 1 && size(X,3) > 1, XX(:,:,size(X,3)) = 0; end
            if mod(iTrial,10) == 0, fprintf('%d ', iTrial); end
        end
        fprintf('\n');
        if strcmpi(g.logtrials, 'off')
            X = 10.^(XX/10);
        else 
            X = XX;
        end
        if strcmpi(g.savetrials, 'off')
            X = mean(X,3);
        end
    else
        [X, f] = spectopo(X, size(X,2), EEG(1).srate, 'plot', 'off', 'boundaries', boundaries, 'nfft', g.nfft, 'verbose', 'off', spec_opt{:});
        X = 10.^(X/10);
    end
elseif strcmpi(g.specmode, 'pmtm')
    if strcmpi(g.logtrials, 'on')
        error('Log trials option cannot be used in conjunction with the PMTM option');
    end
    if all([ EEG.trials ] == 1) && ~isempty(boundaries), disp('Warning: multitaper does not take into account boundaries in continuous data (use ''psd'' method instead)'); end
    fprintf('Computing spectrum using multitaper method:');
    for cind = 1:size(X,1)
        fprintf('.');
        for tind = 1:size(X,3)
            [tmpdat f] = pmtm(X(cind,:,tind), g.nw, g.nfft, EEG(1).srate);
            if cind == 1 && tind == 1
                X2 = zeros(size(X,1), length(tmpdat), size(X,3));
            end
            X2(cind,:,tind) = tmpdat;
        end
    end
    fprintf('\n');
    X = X2;
    if strcmpi(g.savetrials, 'off'), X = mean(X,3); end
elseif strcmpi(g.specmode, 'pburg')
    if strcmpi(g.logtrials, 'on')
        error('Log trials option cannot be used in conjunction with the PBURB option');
    end
    fprintf('Computing spectrum using Burg method:');
    if all([ EEG.trials ] == 1) && ~isempty(boundaries), disp('Warning: pburg does not take into account boundaries in continuous data (use ''psd'' method instead)'); end
    for cind = 1:size(X,1)
        fprintf('.');
        for tind = 1:size(X,3)
            [tmpdat f] = pburg(X(cind,:,tind), g.burgorder, g.nfft, EEG(1).srate);
            if cind == 1 && tind == 1
                X2 = zeros(size(X,1), length(tmpdat), size(X,3));
            end
            X2(cind,:,tind) = tmpdat;
        end
    end
    fprintf('\n');
    X = X2;
    if strcmpi(g.savetrials, 'off'), X = mean(X,3); end
else % fft mode
    %
    if size(X,3) > 1
        % check with X = 1:10; X(2,:) = X(1,:)*2; X(:,:,2) = X;
        X = permute(X, [2 1 3]);
        X = detrend(X);
        X = permute(X, [2 1 3]);
    else
        X = detrend(X')';
    end
    try
        X = bsxfun(@times, X, hamming(size(X,2))'); % apply hamming window even for data trials (not the case in EEGLAB 13)
    catch
        X = bsxfun(@times, X, hamming2(size(X,2))');
    end
    %end
    % if all([ EEG.trials ] == 1) && ~isempty(boundaries), disp('Warning: fft does not take into account boundaries in continuous data (use ''psd'' method instead)'); end
    tmp   = fft(X, g.nfft, 2);
    f     = (1:floor(size(tmp,2)/2)-1) * EEG(1).srate / size(tmp,2); % frequencies of the kept bins, DC removed (match the output of PSD)
    tmp   = tmp(:,2:floor(size(tmp,2)/2),:);

    % To compute spectral density (but still need FFT correction
    %     dens  = f(3)-f(2)
    %     tmp   = tmp(:,2:floor(size(tmp,2)/2),:)/dens;
    
    if strcmpi(g.output, 'power')
        X     = tmp.*conj(tmp);
        if strcmpi(g.logtrials, 'on'), X = 10*log10(X); end
    else
        X = tmp;
        datatype = 'SPECTRUMFFT';
    end
end
eeglab_options;
if option_single
    X = single(X);
end

% Save SPECs in file (all components or channels)
% -----------------------------------------------
fileNames = computeFullFileName( { EEG.filepath }, { EEG.filename });
if strcmpi(g.savefile, 'on')
    options = { options{:} spec_opt{:} 'timerange' g.timerange 'nfft' g.nfft 'specmode' g.specmode };
    if strcmpi(prefix, 'comp')
        savetofile( filename, f, X, 'comp', 1:size(X,1), options, {}, fileNames, g.trialindices, datatype , g.trialinfo, datastamp, trialRows);
    else
        if ~isempty(g.interp)
            savetofile( filename, f, X, 'chan', 1:size(X,1), options, { g.interp.labels }, fileNames, g.trialindices, datatype , g.trialinfo, datastamp, trialRows);
        else
            tmpchanlocs = EEG(1).chanlocs;
            savetofile( filename, f, X, 'chan', 1:size(X,1), options, { tmpchanlocs.labels }, fileNames, g.trialindices, datatype , g.trialinfo, datastamp, trialRows);
        end
    end
end

% Return the selected channels or components and frequencies
% ----------------------------------------------------------
if nargout > 0
    if iscell(reqRows), [~, reqRows] = ismember(lower(reqRows), lower(allRows)); end
    if any(reqRows == 0), error('std_spec: at least one of the requested channels is not in the dataset'); end
    [X, f] = selectfreqs(X(reqRows,:,:), f, g.freqrange);
end
return;

% frequencies in a range, as in std_readfile
% ------------------------------------------
function [X, f] = selectfreqs(X, f, freqrange)
if ~isempty(freqrange)
    keep = f >= freqrange(1) & f <= freqrange(end);
    X = X(:,keep,:);
    f = f(keep);
end

% compute full file names
% -----------------------
function res = computeFullFileName(filePaths, fileNames);
for index = 1:length(fileNames)
    res{index} = fullfile(filePaths{index}, fileNames{index});
end

% -------------------------------------
% saving SPEC information to Matlab file
% -------------------------------------
function savetofile(filename, f, X, prefix, comps, params, labels, dataFiles, dataTrials, datatype , trialInfo, datastamp, trialsource);
    
    disp([ 'Saving SPECTRAL file ''' filename '''' ]);
    allspec = [];
    for k = 1:length(comps)
        allspec = setfield( allspec, [ prefix int2str(comps(k)) ], squeeze(X(k,:,:)));
    end
    if nargin > 6 && ~isempty(labels)
        allspec.labels = labels;
        allspec.chanorder = 1; % the labels are those of the channels (see std_readfile)
    end
    allspec.freqs      = f;
    allspec.parameters = params;
    allspec.datatype   = datatype;
    allspec.datafiles   = dataFiles;
    allspec.datatrials  = dataTrials;
    allspec.trialinfo   = trialInfo;
    if ~isempty(trialsource), allspec.trialsource = trialsource; end
    allspec.average_spec = mean(X,1);
    allspec.datastamp   = datastamp;
    std_savedat(filename, allspec);
    
% -------------------------------------    
% Adapted from Octave version
% -------------------------------------
function c = hamming2(m, opt)

if (nargin < 1 || nargin > 2)
    help hamming;
    return;
end

if (~(isscalar (m) && (m == fix (m)) && (m > 0)))
    error ('hamming: M must be a positive integer');
end

N = m - 1;
if (nargin == 2)
    switch (opt)
        case 'periodic'
            N = m;
        case 'symmetric'
            % Default option, same as no option specified.
        otherwise
            error ('hamming: window type must be either "periodic" or "symmetric"');
    end
end

if (m == 1)
    c = 1;
else
    m = m - 1;
    c = 0.54 - 0.46 * cos (2 * pi * (0 : m)' / N);
end


