% Compute empirical p values under the null hypothesis that observed samples
% come from a given surrogate distribution. The observed value is counted as
% one of the n permutations so that p is (1 + count)/(n + 1) and never zero
% (Phipson and Smyth, 2010, https://doi.org/10.2202/1544-6115.1585). Ties
% with the observed value are counted within a small tolerance, and a NaN
% statistic gives NaN.
%
% This function is based on Arnaud Delorme's statcond:COMPUTE_PVALS
% function from EEGLAB
% 
% Inputs:
%
%   distribution:   [d1 x d2 x ... x dM x n] matrix of surrogate samples. 
%                   distribution(i,j,k,...,:) is a collection of n samples
%                   from a surrogate distribution.
%   observed:       [d1 x d2 x ... x dM] matrix of observations.
%   tail:           'one', 'right' or 'upper' (right tail), 'left' or 'lower'
%                   (left tail), or 'both' (two sided test, twice the smaller
%                   tail capped at 1)
% Outputs:
%   
%   pvals:          [d1 x d2 x ... x dM] matrix of p values specifying
%                   probability of Type I error in rejecting the null 
%                   hypothesis
% 
% Author: Tim Mullen and Arnaud Delorme, SCCN/INC/UCSD

% Copyright: Tim Mullen and Arnaud Delorme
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

function pvals = stat_surrogate_pvals(distribution,observed,tail)
numDims = ndims(distribution);
if iscolumn(distribution)
	numDims = 1;
end

n = size(distribution, numDims);

% rounding can make a permutation that ties with the observed value look smaller
tol = 100*eps('single')*abs(observed);
tol(isinf(tol)) = 0;

% count the observed value as one of the permutations (Phipson & Smyth, 2010)
p_right = (1 + sum(bsxfun(@ge, distribution, observed-tol), numDims)) / (n+1);
p_left  = (1 + sum(bsxfun(@le, distribution, observed+tol), numDims)) / (n+1);

if any(strcmpi(tail, {'right', 'upper', 'one'}))
	pvals = p_right;
elseif any(strcmpi(tail, {'left', 'lower'}))
	pvals = p_left;
elseif strcmpi(tail, 'both')
	pvals = min(1, 2*min(p_right, p_left));
else
	error('invalid value for tail: "%s", should be left, lower, right, upper, one or both', tail);
end
pvals(isnan(observed)) = NaN; % undefined statistic, for example identical conditions

end
