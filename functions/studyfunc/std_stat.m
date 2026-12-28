% STD_STAT - compute statistics for ERP/spectral traces or ERSP/ITC images
%              of a component or channel cluster in a STUDY.
% Usage:
%          >> [pcond, pgroup, pinter, statscond, statsgroup, statsinter] = std_stat( data, 'key', 'val', ...)
% Inputs:
%  data  -  [cell array] mean data for each subject group and/or data
%           condition. For example, to compute mean ERPs statistics from a
%           STUDY for epochs of 800 frames in two conditions from three
%           groups of 12 subjects:
%
%           >> data = { [800x12] [800x12] [800x12];... % 3 groups, cond 1
%                       [800x12] [800x12] [800x12] };  % 3 groups, cond 2
%           >> pcond = std_stat(data, 'condstats', 'on');
%
%           By default, parametric statistics are computed across subjects
%           in the three groups. See below and >> help statcond
%           for more information about the statistical computations.
%
% Statistics options (EEGLAB):
%  'groupstats'  - ['on'|'off'] Compute (or not) statistics across groups.
%                  {default: 'off'}
%  'condstats'   - ['on'|'off'] Compute (or not) statistics across groups.
%                  {default: 'off'}
%  'method'      - ['parametric'|'permutation'] Type of statistics to use
%                  default is 'parametric'. 'perm' and 'param' legacy
%                  abbreviations are still functional.
%  'naccu'       - [integer] Number of surrogate averages to accumulate when
%                  computing permutation-based statistics. When empty
%                  ('auto'), use max(2000, ceil(40/alpha)) with the smallest
%                  alpha. This gives 2000 for 0.05 or no threshold and
%                  4000 for 0.01. A user-specified count is used as is.
%                  With 'bonferoni' or 'holms' and N tests, a count below
%                  floor(2*N/alpha) triggers a warning, since no two-sided
%                  test can then pass. In the statistics window
%                  (pop_statparams), this is the 'Randomization (n)' box.
%                  'auto' in that box (or [] from the command line) lets
%                  EEGLAB choose {default: []}
%  'alpha'       - [NaN|p-value] threshold for computing p-value. In this
%                  function, it is only used to compute naccu above. NaN
%                  means that no threshold has been set.
%  'mcorrect'    - ['none'|'fdr'] apply correcting for multiple comparisons.
%  'sphericity'  - ['assumed'|'gg'] sphericity assumption for repeated
%                  factors in mixed designs ('gg' uses Greenhouse-Geisser).
%                  {default: 'assumed'}
%  'subjects'    - [cell array] cell array of subject ID cell arrays with
%                  the same dimensions as 'data', used to match repeated
%                  measurements in mixed designs. When absent or empty,
%                  column i in every row of the paired variable within each
%                  group is assumed to belong to the same subject.
%  'mode'        - ['eeglab'|'fieldtrip'] statistical framework to use. 
%                  'eeglab' uses EEGLAB statistical functions and 'fieldtrip'
%                  uses Fieldtrip statistical functions. Default is 'eeglab'.
%
% Fieldtrip statistics options:
%  'fieldtripnaccu'   - 'numrandomization' Fieldtrip parameter
%  'fieldtripalpha'   - 'alpha' Fieldtrip parameter. Default is 0.05.
%  'fieldtripmethod'  - 'method' Fieldtrip parameter. Default is 'analytic'
%  'fieldtripmcorrect' - ['cluster'|'max'|'fdr'|'holms'|'bonferoni'|'none']. 
%                        Default is 'none'.
%  'fieldtripclusterparam' - string or cell array for optional parameters
%                            for cluster correction method, see function
%                            ft_statistics_montecarlo for more information.
%  'fieldtripchannelneighbor' - Fieldtrip channel neighbour structure for 
%                               cluster correction method, see function
%                               std_prepare_neighbors for more information.
% Legacy parameters:
%   'threshold'  - now 'alpha'
%   'statistics' - now 'method'  
%
% Outputs:
%  pcond        - [cell] condition pvalues or mask (0 or 1) if an alpha value
%                 is selected. One element per group.
%  pgroup       - [cell] group pvalues or mask (0 or 1). One element per 
%                 condition.
%  pinter       - [cell] three elements, condition pvalues (group collapsed),
%                 group pvalues (condition collapsed) and interaction pvalues.
%                 In 'fieldtrip' mode, an unpaired variable is collapsed by
%                 concatenating subjects across its cells, whereas a paired
%                 variable is collapsed by averaging across its cells for each
%                 subject (unless 'singletrials' is 'on', which concatenates
%                 trials). Averaging requires matching subject counts and
%                 assumes the same subject order in each cell (if different
%                 subjects are missing from two cells with equal counts,
%                 std_stat cannot detect the mismatch). The interaction
%                 (pinter{3}) is not available with FieldTrip statistics and
%                 remains empty.
%  statcond     - [cell] condition statistic values (F or T).
%  statgroup    - [cell] group pvalues or mask (0 or 1). One element per 
%                 condition.
%  statinter    - [cell] three elements, condition statistics (group collapsed),
%                 group statistics (condition collapsed) and interaction F
%                 statistics. In 'fieldtrip' mode, the other variable is
%                 collapsed as described for pinter, and the third element
%                 (interaction) is empty because interaction is not available
%                 with FieldTrip statistics.
%
% Author: Arnaud Delorme, CERCO, CNRS, 2006-
%
% See also: STATCOND

% Copyright (C) Arnaud Delorme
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

function [pcond, pgroup, pinter, statscond, statsgroup, statsinter] = std_stat(data, varargin)

pgroup = {};
pcond  = {};
pinter = {};
if nargin < 1
    help std_stat;
    return;
end

% decode inputs
% -------------
if ~isempty(varargin) && isstruct(varargin{1})
    opt   = varargin{1};
    varargin(1) = [];
else
    opt = [];
end
if ~isempty(varargin) ||isempty(opt)
    opt = pop_statparams(opt, varargin{:});
end

if ~isfield(opt, 'paired'), opt.paired = { 'off' 'off' }; end
if length(opt.paired) > 2, opt.paired = opt.paired(1:2); end % the other design variables have a single value
if isfield(opt, 'cluster'), error('Unknown parameter ''cluster'''); end
if any(any(cellfun('size', data, 2)==1)), opt.groupstats = 'off'; opt.condstats = 'off'; end
if isempty(opt.eeglab.naccu)
    opt.eeglab.naccu = max(2000, ceil(40/min(opt.eeglab.alpha))); % max ignores NaN (no threshold)
end
if ~isreal(data{1})
    fprintf('*** ITC significance - converting complex values to absolute amplitude ***\n');
    for ind = 1:length(data(:))
        data{ind} = abs(data{ind});
    end
end
nc = size(data,1);
ng = size(data,2);

% compute significance mask
% -------------------------
pcond  = {};
pgroup = {};
pinter = {};
statscond  = {};
statsgroup = {};
statsinter = {};
if strcmpi(opt.mode, 'eeglab')
    % EEGLAB statistics
    % -----------------
    if strcmpi(opt.condstats, 'on') && nc > 1
        for g = 1:ng
            [F, df, pval] = statcond(data(:,g), 'method', opt.eeglab.method, 'naccu', opt.eeglab.naccu, 'paired', opt.paired{1});
            pcond{g}     = squeeze(pval);
            statscond{g} = squeeze(F);
        end
    end
    if strcmpi(opt.groupstats, 'on') && ng > 1
        for c = 1:nc
            [F, df, pval] = statcond(data(c,:), 'method', opt.eeglab.method, 'naccu', opt.eeglab.naccu, 'paired', opt.paired{2});
            pgroup{c}     = squeeze(pval);
            statsgroup{c} = squeeze(F);
        end
    end
    if ( strcmpi(opt.groupstats, 'on') || strcmpi(opt.condstats, 'on') ) && ng > 1 && nc > 1
        isMixed = length(opt.paired) == 2 && ...
            ((strcmpi(opt.paired{1}, 'on') && strcmpi(opt.paired{2}, 'off')) || ...
             (strcmpi(opt.paired{1}, 'off') && strcmpi(opt.paired{2}, 'on')));
        if isMixed && isfield(opt, 'singletrials') && strcmpi(opt.singletrials, 'on')
            fprintf('Single-trial mixed design: treating trials as independent observations.\n');
            [F, df, pval] = statcond(data, 'method', opt.eeglab.method, 'naccu', opt.eeglab.naccu, 'paired', 'off');
            for index = 1:length(pval)
                pinter{index} = squeeze(pval{index});
                statsinter{index} = squeeze(F{index});
            end
        elseif isMixed
            dataMixed = data;
            if isfield(opt, 'subjects'), subjMixed = opt.subjects; else subjMixed = {}; end
            swapFactors = strcmpi(opt.paired{1}, 'off') && strcmpi(opt.paired{2}, 'on');
            if swapFactors
                dataMixed = dataMixed.';
                if ~isempty(subjMixed), subjMixed = subjMixed.'; end
            end
            if isfield(opt.eeglab, 'sphericity') && ~isempty(opt.eeglab.sphericity)
                sphericity = opt.eeglab.sphericity;
            else
                sphericity = 'assumed';
            end
            try
                [F, df, pval] = statcondmixed(dataMixed, 'method', opt.eeglab.method, ...
                    'naccu', opt.eeglab.naccu, 'subjects', subjMixed, 'sphericity', sphericity);
                if swapFactors
                    pval([1 2]) = pval([2 1]);
                    F([1 2])    = F([2 1]);
                end
                for index = 1:length(pval)
                    pinter{index} = squeeze(pval{index});
                    statsinter{index} = squeeze(F{index});
                end
            catch err
                if any(strcmp(err.identifier, {'statcondmixed:incomplete', 'statcondmixed:ambiguous', 'statcondmixed:bootstrap'})) && ...
                        isfield(opt, 'effect') && strcmpi(opt.effect, 'marginal')
                    warning(err.identifier, '%s', err.message);
                    pinter = {};
                    statsinter = {};
                else
                    rethrow(err);
                end
            end
        else
            [F, df, pval] = statcond(data, 'method', opt.eeglab.method, 'naccu', opt.eeglab.naccu, 'paired', opt.paired{1});
            for index = 1:length(pval)
                pinter{index} = squeeze(pval{index});
                statsinter{index} = squeeze(F{index});
            end
        end
    end
    
    if ~isempty(opt.groupstats) || ~isempty(opt.condstats)
        if ~strcmpi(opt.eeglab.mcorrect, 'none'),
            disp([ 'Applying ' upper(opt.eeglab.mcorrect) ' correction for multiple comparisons' ]);
            allp = [ pcond pgroup pinter ];
            if ~isempty(allp) && any(strcmpi(opt.eeglab.mcorrect, { 'bonferoni' 'holms' })) && ~strncmpi(opt.eeglab.method, 'param', 5)
                ntests = numel(allp{1});
                alpha = min(opt.eeglab.alpha);
                minNaccu = floor(2*ntests/alpha); % smallest two-sided p is 2/(naccu+1)
                if opt.eeglab.naccu < minNaccu
                    warning('std_stat: too few permutations (%d) for %s correction of %d tests at p<%g. Use at least %d permutations. With fewer, no two-sided test can pass.', ...
                        opt.eeglab.naccu, opt.eeglab.mcorrect, ntests, alpha, minNaccu);
                end
            end
            for ind = 1:length(pcond),  pcond{ind}  = mcorrect( pcond{ind} , opt.eeglab.mcorrect ); end
            for ind = 1:length(pgroup), pgroup{ind} = mcorrect( pgroup{ind}, opt.eeglab.mcorrect ); end
            if ~isempty(pinter),
                pinter{1} = mcorrect(pinter{1}, opt.eeglab.mcorrect);
                pinter{2} = mcorrect(pinter{2}, opt.eeglab.mcorrect);
                pinter{3} = mcorrect(pinter{3}, opt.eeglab.mcorrect);
            end
        end
        if ~isnan(opt.eeglab.alpha)
            for ind = 1:length(pcond),  pcond{ind}  = applythreshold(pcond{ind},  opt.eeglab.alpha); end
            for ind = 1:length(pgroup), pgroup{ind} = applythreshold(pgroup{ind}, opt.eeglab.alpha); end
            for ind = 1:length(pinter), pinter{ind} = applythreshold(pinter{ind}, opt.eeglab.alpha); end
        end
    end
else
    if ~exist('ft_freqstatistics'), error('Install Fieldtrip-lite to use Fieldtrip statistics'); end

    % Fieldtrip statistics
    % --------------------
    params = {};
    if strcmpi(opt.fieldtrip.mcorrect, 'cluster')
        params = eval( [ '{' opt.fieldtrip.clusterparam '}' ]);
        if isempty(opt.fieldtrip.channelneighbor), opt.fieldtrip.channelneighbor = struct([]); end
        params = { params{:} 'neighbours' opt.fieldtrip.channelneighbor }; % channelneighbor is empty if only one channel selected
    end
    params = { params{:} 'method', opt.fieldtrip.method, 'naccu', opt.fieldtrip.naccu 'mcorrect' opt.fieldtrip.mcorrect 'alpha' opt.fieldtrip.alpha 'numrandomization' opt.fieldtrip.naccu };
    params = { params{:} 'structoutput' 'on' }; % before if ~isnan(opt.fieldtrip.alpha), end
    
    pinter = cell(1,3);
    statsinter = cell(1,3);
    if strcmpi(opt.condstats, 'on') && nc > 1
        for g = 1:ng
            % marginal effect
            [F, df, pval]  = statcondfieldtrip(data(:,g), 'paired', opt.paired{1}, params{:});
            pcond{g}     = applymask( F, opt.fieldtrip);
            statscond{g} = squeeze(F.stat);
        end
        if ng > 1
            [pinter{1}, statsinter{1}] = maineffect(data, opt.paired{1}, opt.paired{2}, opt, params);
        end
    else
        pcond = {};
    end
    if strcmpi(opt.groupstats, 'on') && ng > 1
        for c = 1:nc
            % marginal effect
            [F, df, pval]   = statcondfieldtrip(data(c,:), 'paired', opt.paired{2}, params{:});
            pgroup{c}     = applymask( F, opt.fieldtrip);
            statsgroup{c} = squeeze(F.stat);
        end
        if nc > 1
            [pinter{2}, statsinter{2}] = maineffect(data', opt.paired{2}, opt.paired{1}, opt, params);
        end
    else
        pgroup = {};
    end
    if strcmpi(opt.condstats, 'on') && strcmpi(opt.groupstats, 'on') && nc > 1 && ng > 1 && ...
            (~isfield(opt, 'effect') || strcmpi(opt.effect, 'main'))
        fprintf('Interaction is not available with FieldTrip statistics.\n');
    end
end

% collapse other variable and compute FieldTrip main effect
% ---------------------------------------------------------
function [p, stat] = maineffect(data, paired, otherpaired, opt, params)

p = [];
stat = [];
singletrials = isfield(opt, 'singletrials') && strcmpi(opt.singletrials, 'on');
average = strcmpi(otherpaired, 'on') && ~singletrials;
nd = max(cellfun(@ndims, data(:)));
newdata = cell(size(data, 1), 1);
for r = 1:size(data, 1)
    if average
        nsubjs = cellfun(@(x) size(x, nd), data(r, :));
        if any(nsubjs ~= nsubjs(1))
            if isfield(opt, 'effect') && strcmpi(opt.effect, 'marginal')
                return;
            end
            error('Cannot compute main effect: some subjects lack a level of the paired variable. Use marginal statistics instead.');
        end
        newdata{r,1} = mean(cat(nd+1, data{r,:}), nd+1);
    else
        newdata{r,1} = cat(nd, data{r,:});
    end
end
[F, df, pval] = statcondfieldtrip(newdata, 'paired', paired, params{:}); %#ok<ASGLU>
p    = applymask(F, opt.fieldtrip);
stat = squeeze(F.stat);

% apply mask for fieldtrip data
% -----------------------------
function p = applymask(F, fieldtrip)

if ~isnan(fieldtrip.alpha), p = squeeze(F.mask);
else
    p = squeeze(F.pval);
    if ~strcmpi(fieldtrip.mcorrect, 'none')
        p(~F.mask) = 1;
    end
end

% apply stat threshold to data for EEGLAB stats
% ---------------------------------------------
function newdata = applythreshold(data, threshold)

threshold = sort(threshold);
newdata = zeros(size(data));
for index = 1:length(threshold)
    inds = data < threshold(index);
    data(inds)    = 1;
    newdata(inds) = length(threshold)-index+1;
end

% compute correction for multiple comparisons
% -------------------------------------------
function pvals = mcorrect(pvals, method);

switch method
    case {'no' 'none'}, return;
    case 'bonferoni', pvals = pvals*prod(size(pvals));
    case 'holms'
        [sorted, ind] = sort(pvals(:));
        n   = numel(pvals);
        adj = min(cummax(sorted.*(n:-1:1)'), 1);
        adj(isnan(sorted)) = NaN; % cummax skips NaN
        pvals(ind) = adj;
    case 'fdr',       pvals = fdr(pvals);
    otherwise error(['Unknown method ''' method ''' for correction for multiple comparisons' ]);
end        
        
