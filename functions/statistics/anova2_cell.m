%  ANOVA2_CELL - compute F-values in cell array using ANOVA.
%
% Usage:
%    >> [FC FR FI dfc dfr dfi] = anova2_cell( data );
%
% Inputs:
%   data       = cell array of independent arrays to be compared. The last
%                dimension of each array is observations and may differ across
%                cells. Uses Type III sums of squares.
% Outputs:
%   FC   - F-value for columns.
%   FR   - F-value for rows.
%   FI   - F-value for interaction.
%   dfc  - degree of freedom for columns.
%   dfr  - degree of freedom for rows.
%   dfi  - degree of freedom for interaction.
%
% Note: the advantage over the ANOVA2 function of Matlab statistical
%       toolbox is that this function works on arrays (see examples). Note
%       also that you still need the statistical toolbox to assess
%       significance using the FCDF function. The other advantage is that
%       this function will work with complex numbers.
%
% Example:
%   a = { rand(1,10) rand(1,10) rand(1,10); rand(1,10) rand(1,10) rand(1,10) }
%   [FC FR FI dfc dfr dfi] = anova2_cell(a)
%   signifC = betainc(dfc(2)./(dfc(2)+dfc(1).*FC), dfc(2)/2, dfc(1)/2)
%   signifR = betainc(dfr(2)./(dfr(2)+dfr(1).*FR), dfr(2)/2, dfr(1)/2)
%   signifI = betainc(dfi(2)./(dfi(2)+dfi(1).*FI), dfi(2)/2, dfi(1)/2)
%
%   % for comparison 
%   anova2(  [ a{1,1}' a{1,2}' a{1,3}'; a{2,1}' a{2,2}' a{2,3}' ], 10) 
%
%   b = { [ a{1,1}; a{1,1} ] [ a{1,2}; a{1,2} ] [ a{1,3}; a{1,3} ];
%         [ a{2,1}; a{2,1} ] [ a{2,2}; a{2,2} ] [ a{2,3}; a{2,3} ] }
%   [FC FR FI dfc dfr dfi] = anova2_cell(b)
%
%   c{1,1} = reshape(repmat(b{1,1}, [2 1]),2,2,10);
%   c{1,2} = reshape(repmat(b{1,2}, [2 1]),2,2,10);
%   c{1,3} = reshape(repmat(b{1,3}, [2 1]),2,2,10);
%   c{2,3} = reshape(repmat(b{2,3}, [2 1]),2,2,10);
%   c{2,2} = reshape(repmat(b{2,2}, [2 1]),2,2,10);
%   c{2,1} = reshape(repmat(b{2,1}, [2 1]),2,2,10)
%   [FC FR FI dfc dfr dfi] = anova2_cell(c)
%
% Author: Arnaud Delorme, SCCN/INC/UCSD, La Jolla, 2005
%
% Reference:
%   Schaum's outlines in statistics (3rd edition). 1999. Mc Graw-Hill.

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

function [FC, FR, FI, freeC, freeR, freeI] = anova2_cell(data)
    
    % compute all means and all std
    % -----------------------------
    a = size(data,1);
    b = size(data,2);
    nd = max(cellfun(@myndims, data(:)));   % the first cell may hold one observation
    n  = cellfun('size', data, nd);         % observations per cell
    if any(n(:) ~= n(1))
        [FC, FR, FI, freeC, freeR, freeI] = anova2_unequal(data, n, nd);
        return;
    end
    c  = n(1);
    sz = size(data{1});
    
    VE = zeros( [ sz(1:end-1) 1], 'double' );
    m  = zeros( [ sz(1:end-1) size(data) ], 'double' );
    if c > 0
        idx = repmat({':'}, 1, nd);
        idx{nd} = 1;
        first = double(data{1}(idx{:}));
        constant = true(size(first));
    end
    for i = 1:a
        for ii = 1:b
            vals = double(data{i,ii});
            if c > 0
                constant = constant & all(bsxfun(@eq, vals, first), nd);
            end
            tmpm = mymean(vals, nd);
            switch nd
                case 1, m(i,ii) = tmpm;
                case 2, m(:,i,ii) = tmpm;
                case 3, m(:,:,i,ii) = tmpm;
                case 4, m(:,:,:,i,ii) = tmpm;
                case 5, m(:,:,:,:,i,ii) = tmpm;
                case 6, m(:,:,:,:,:,i,ii) = tmpm;
                case 7, m(:,:,:,:,:,:,i,ii) = tmpm;
                otherwise error('Dimension not supported');
            end
            if ~isreal(vals)
                vals = abs(vals);
            end
            VE = VE+sum( bsxfun(@minus, vals, tmpm).^2, nd);
        end
    end
    X  = mean(mean(m,nd+1),nd);
    Xj = mean(m,nd+1);
    Xk = mean(m,nd);
    VR = b*c*sum( bsxfun(@minus, Xj, X).^2, nd);
    VC = a*c*sum( bsxfun(@minus, Xk, X).^2, nd+1 );
    VI = c*sum( sum( bsxfun(@plus, bsxfun(@minus, bsxfun(@minus, m, Xj), Xk), X).^2, nd+1 ), nd );
        
% before bsxfun
%     VR = b*c*sum( (Xj-repmat(X, [ones(1,nd-1) size(Xj,nd  )])).^2, nd   );
%     VC = a*c*sum( (Xk-repmat(X, [ones(1,nd  ) size(Xk,nd+1)])).^2, nd+1 );
%     
%     Xj = repmat(Xj, [ones(1,nd)   size(m,nd+1) ]);
%     Xk = repmat(Xk, [ones(1,nd-1) size(m,nd)  1]);
%     VI = c*sum( sum( ( m - Xj - Xk + repmat(X, [ones(1,nd-1) size(m,nd) size(m,nd+1)]) ).^2, nd+1 ), nd );
    
%     if nd == 1
%         
%         VE = 0;
%         m  = zeros( size(data), 'single' );
%         for i = 1:a
%             for ii = 1:b
%                 m(i,ii) = mymean(data{i,ii});
%                 VE      = VE+sum( (dataabs{i,ii}-m(i,ii)).^2 );
%             end
%         end
%         X  = mean(mean(m));
%         Xj = mean(m,2);
%         Xk = mean(m,1);
%         VR = b*c*sum( (Xj-X).^2 );
%         VC = a*c*sum( (Xk-X).^2 );
%         
%         Xj = repmat(Xj, [1 size(m,2) ]);
%         Xk = repmat(Xk, [size(m,1)  1]);
%         VI = c*sum( sum( ( m - Xj - Xk + X ).^2 ) );
%         
%     elseif nd == 2
% 
%         VE = zeros( size(data{1},1),1, 'single');
%         m  = zeros( [ size(data{1},1) size(data) ], 'single' );
%         for i = 1:a
%             for ii = 1:b
%                 tmpm = mymean(data{i,ii}, 2);
%                 m(:,i,ii) = tmpm;
%                 VE        = VE+sum( (dataabs{i,ii}-repmat(tmpm, [1 size(data{i,ii},2)])).^2, 2);
%             end
%         end
%         X  = mean(mean(m,3),2);
%         Xj = mean(m,3);
%         Xk = mean(m,2);
%         VR = b*c*sum( (Xj-repmat(X, [1 size(Xj,2)])).^2, 2 );
%         VC = a*c*sum( (Xk-repmat(X, [1 1 size(Xk,3)])).^2, 3 );
%         
%         Xj = repmat(Xj, [1 1 size(m,3) ]);
%         Xk = repmat(Xk, [1 size(m,2)  1]);
%         VI = c*sum( sum( ( m - Xj - Xk + repmat(X, [1 size(m,2) size(m,3)]) ).^2, 3), 2 );
%         
%     elseif nd == 3
%         
%         VE = zeros( size(data{1},1), size(data{1},2), 'single' );
%         m  = zeros( [ size(data{1},1) size(data{1},2) size(data) ], 'single' );
%         for i = 1:a
%             for ii = 1:b
%                 tmpm = mymean(data{i,ii}, 3);
%                 m(:,:,i,ii) = tmpm;
%                 VE          = VE+sum( (dataabs{i,ii}-repmat(tmpm, [1 1 size(data{i,ii},3)])).^2, 3);
%             end
%         end
%         X  = mean(mean(m,4),3);
%         Xj = mean(m,4);
%         Xk = mean(m,3);
%         VR = b*c*sum( (Xj-repmat(X, [1 1 size(Xj,3)  ])).^2, 3 );
%         VC = a*c*sum( (Xk-repmat(X, [1 1 1 size(Xk,4)])).^2, 4 );
%         
%         Xj = repmat(Xj, [1 1 1 size(m,4) ]);
%         Xk = repmat(Xk, [1 1 size(m,3)  1]);
%         VI = c*sum( sum( ( m - Xj - Xk + repmat(X, [1 1 size(m,3) size(m,4)]) ).^2, 4 ), 3 );
%                 
%     else % nd == 4
%         
%         VE = zeros( size(data{1},1), size(data{1},2), size(data{1},3), 'single' );
%         m  = zeros( [ size(data{1},1) size(data{1},2) size(data{1},3) size(data) ], 'single' );
%         for i = 1:a
%             for ii = 1:b
%                 tmpm = mymean(data{i,ii}, 4);
%                 m(:,:,:,i,ii) = tmpm;
%                 VE            = VE+sum( (dataabs{i,ii}-repmat(tmpm, [1 1 1 size(data{i,ii},4)])).^2, 4);
%             end
%         end
%         X  = mean(mean(m,5),4);
%         Xj = mean(m,5);
%         Xk = mean(m,4);
%         VR = b*c*sum( (Xj-repmat(X, [1 1 1 size(Xj,4)  ])).^2, 4 );
%         VC = a*c*sum( (Xk-repmat(X, [1 1 1 1 size(Xk,5)])).^2, 5 );
%         
%         Xj = repmat(Xj, [1 1 1 1 size(m,5) ]);
%         Xk = repmat(Xk, [1 1 1 size(m,4)  1]);
%         VI = c*sum( sum( ( m - Xj - Xk + repmat(X, [1 1 1 size(m,4) size(m,5)]) ).^2, 5 ), 4 );
%                 
%     end
    
    % Rounded means can give nonzero sums of squares for identical observations.
    if c > 0
        VE(constant) = 0;
        VC(constant) = 0;
        VR(constant) = 0;
        VI(constant) = 0;
    end
    SR2 = VR/(a-1);
    SC2 = VC/(b-1);
    SI2 = VI/(a-1)/(b-1);
    SE2 = VE/(a*b*(c-1));
    
    FR = SR2./SE2; % rows
    FC = SC2./SE2; % columns
    FI = SI2./SE2; % interaction
    
    freeR = [ a-1 a*b*(c-1) ];
    freeC = [ b-1 a*b*(c-1) ];
    freeI = [ (a-1)*(b-1) a*b*(c-1) ];

% unequal cells: Type III sums of squares, from contrasts of the cell means
% ------------------------------------------------------------------------
function [FC, FR, FI, freeC, freeR, freeI] = anova2_unequal(data, n, nd)

    [a, b] = size(n);
    dfe    = sum(n(:)) - a*b;
    freeR  = [ a-1 dfe ];
    freeC  = [ b-1 dfe ];
    freeI  = [ (a-1)*(b-1) dfe ];
    sz     = size(data{1}); sz(end+1:nd) = 1;
    sz     = [ sz(1:nd-1) 1 1 ];
    if any(n(:) == 0), FC = nan(sz); FR = FC; FI = FC; return; end
    
    % cell mean = first observation + mean difference from it. These parts are 
    % kept apart so that no digit is lost when the data hardly vary
    parts = zeros(prod(sz), a*b, 2);
    VE    = 0;
    for i = 1:a*b
        vals = reshape(double(data{i}), prod(sz), n(i));
        ref  = vals(:,1);
        vals = bsxfun(@minus, vals, ref);
        tmpm = mean(vals, 2);
        if ~isreal(data{i}) % deal with complex numbers
            vals = absdiff(vals, ref);
            tmpm = absdiff(tmpm, ref);
            [ref, parts(:,i,3)] = exactabs(ref);
        end
        parts(:,i,1) = ref;
        parts(:,i,2) = tmpm;
        VE = VE+sum( bsxfun(@minus, vals, tmpm).^2, 2);
    end
    
    Da = [ eye(a-1) -ones(a-1,1) ];
    Db = [ eye(b-1) -ones(b-1,1) ];
    VR = contrastss(parts, n, kron(ones(1,b), Da));
    VC = contrastss(parts, n, kron(Db, ones(1,a)));
    VI = contrastss(parts, n, kron(Db, Da));
    FR = reshape( VR/(a-1)./(VE/dfe), sz);
    FC = reshape( VC/(b-1)./(VE/dfe), sz);
    FI = reshape( VI/(a-1)/(b-1)./(VE/dfe), sz);

% sum of squares of the contrasts L of the cell means, which are sums of parts
% no matrix product because its rounding depends on the number of rows
function SS = contrastss(parts, n, L)
    SS = zeros(size(parts,1), 1);
    if isempty(L), return; end
    W  = inv(chol(L*diag(1./n(:))*L')'); % weights that make the contrasts orthonormal
    q  = zeros(size(parts,1), size(L,1));
    for i = 1:size(L,1)
        cells  = find(L(i,:));
        terms  = bsxfun(@times, parts(:,cells,:), L(i,cells));
        q(:,i) = exactsum(terms(:,:));
        z = 0;
        for j = 1:i
            z = z + W(i,j)*q(:,j);
        end
        SS = SS + z.^2;
    end

% sum of the columns of x. When they cancel, each pass replaces x by partial sums
% and their rounding errors (Ogita et al. 2005, doi 10.1137/030601818)
function s = exactsum(x)
    s = 0; total = 0;
    for j = 1:size(x,2)
        s     = s + x(:,j);
        total = total + abs(x(:,j));
    end
    rows = find(abs(s) < 0.001*total);
    x    = x(rows,:);
    for pass = 1:size(x,2)
        if isempty(rows), return; end
        tmps = 0;
        for j = 2:size(x,2)
            t        = x(:,j-1) + x(:,j);
            z        = t - x(:,j-1);
            x(:,j-1) = (x(:,j-1) - (t-z)) + (x(:,j)-z);
            x(:,j)   = t;
            tmps     = tmps + x(:,j-1);
        end
        s(rows) = tmps + x(:,end);
        again   = abs(s(rows)) < eps*total(rows); % the first pass is not enough
        rows    = rows(again);
        x       = x(again,:);
    end

function [h, err] = exactabs(z) % abs(z) is h + err, where err is the rounding error of h
    h     = abs(z);
    [~,k] = log2(h);
    x = bsxfun(@times, [real(z) imag(z) h], pow2(-k));
    a = double(single(x)); % a.^2 and a.*(x-a) have no rounding error
    x = [a.^2 2*a.*(x-a) (x-a).^2];
    x(:,3:3:9) = -x(:,3:3:9);
    err = exactsum(x) ./ (2*h.*pow2(-k)) .* pow2(k);
    err(h == 0) = 0;

function d = absdiff(x, ref) % abs(ref+x) - abs(ref), without loss of digits when x is small
    d = (2*real(bsxfun(@times, conj(ref), x)) + abs(x).^2) ./ bsxfun(@plus, abs(bsxfun(@plus, ref, x)), abs(ref));
    d(x == 0) = 0;

function val = myndims(a)
    if ndims(a) > 2
        val = ndims(a);
    else
        if size(a,1) == 1,
            val = 2;
        elseif size(a,2) == 1,
            val = 1;
        else
            val = 2;
        end
    end; 
  
function res = mymean( data, varargin) % deal with complex numbers
    res = mean( double(data), varargin{:});
    if ~isreal(data)
        res = abs( res );
    end
