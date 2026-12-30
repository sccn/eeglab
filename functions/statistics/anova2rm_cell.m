% ANOVA2RM_CELL - compute F-values in cell array using repeated measure
%                    ANOVA.
%
% Usage:
%    >> [FR FC FI dfr dfc dfi] = anova2rm_cell( data );
%
% Inputs:
%   data       = data consisting of PAIRED arrays to be compared. The last 
%                dimension of the data array is used to compute ANOVA.
% Outputs:
%   F-values are NaN where both the effect and its error are zero.
%   FR   - F-value for rows.
%   FC   - F-value for columns.
%   FI   - F-value for interaction.
%   dfr  - degree of freedom for rows.
%   dfc  - degree of freedom for columns.
%   dfi  - degree of freedom for interaction.
%
% Note: this function is inspired from rm_anova available at 
%       http://www.mathworks.se/matlabcentral/fileexchange/6874-two-way-rep
%       eated-measures-anova
%       It allows for fast computation of about 20 thousands ANOVA per
%       second. It is different from anova2_cell which mimics the ANOVA
%       function from the Matlab statistical toolbox. This function
%       computes true repeated measure ANOVA.
%
% Example:
%   a = { rand(1,10) rand(1,10) rand(1,10); rand(1,10) rand(1,10) rand(1,10) }
%   [FR FC FI dfr dfc dfi] = anova2rm_cell(a)
%   signifC = betainc(dfc(2)./(dfc(2)+dfc(1).*FC), dfc(2)/2, dfc(1)/2)
%   signifR = betainc(dfr(2)./(dfr(2)+dfr(1).*FR), dfr(2)/2, dfr(1)/2)
%   signifI = betainc(dfi(2)./(dfi(2)+dfi(1).*FI), dfi(2)/2, dfi(1)/2)
%
%   % for comparison 
%   z = zeros(10,1); o = ones(10,1); t = ones(10,1)*2;
%   rm_anova2(  [ a{1,1}';a{1,2}';a{1,3}';a{2,1}';a{2,2}';a{2,3}' ], ...
%               repmat([1:10]', [6 1]), [o;o;o;z;z;z], [z;o;t;z;o;t], {'a','b'})
%
%   c = { rand(200,400,10) rand(200,400,10); ...
%         rand(200,400,10) rand(200,400,10)};
%   [FR FC FI dfr dfc dfi] = anova2rm_cell(c) % computes 200x400 ANOVAs
%
% Author: Arnaud Delorme, SCCN/INC/UCSD, La Jolla, 2010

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

function [fA fB fAB dfApair dfBpair dfABpair] = anova2rm_cell(data)

% Keep each point (including any resampling draw) separate from participants.
sz = size(data{1});
if iscolumn(data{1}), sz = [1 sz(1)]; end
n = sz(end);
outSize = [sz(1:end-1) 1];
[a, b] = size(data);
Y = zeros(prod(outSize), n, a, b);
for i = 1:numel(data)
    Y(:,:,i) = reshape(data{i}, [], n);
end

% Center each factor relative to its first level before averaging over
% the other factor. Identical levels then give exactly zero differences.
rows = Y - Y(:,:,1,:);
rows = rows - mean(rows, 3);
[fA, dfApair] = effect_f(mean(rows, 4), a-1, outSize);

Y = Y - Y(:,:,:,1);
Y = Y - mean(Y, 4);
[fB, dfBpair] = effect_f(mean(Y, 3), b-1, outSize);

% The interaction is centered along both axes.
rows = rows - rows(:,:,:,1);
rows = rows - mean(rows, 4);
[fAB, dfABpair] = effect_f(rows, (a-1)*(b-1), outSize);

function [f, df] = effect_f(Z, dfEffect, outSize)
% Pool the effect levels, keeping points and participants separate.
n = size(Z, 2);
Z = reshape(Z, size(Z, 1), n, []);
m = mean(Z, 2);
% Center the error relative to the first participant as well. A constant
% nonzero score can otherwise differ from its rounded mean.
Z = Z - Z(:,1,:);
Z = Z - mean(Z, 2);
ssEffect = n * sum(m.^2, 3);
ssError = sum(sum(Z.^2, 2), 3);
df = [dfEffect dfEffect*(n-1)];
f = reshape((ssEffect / df(1)) ./ (ssError / df(2)), outSize);
