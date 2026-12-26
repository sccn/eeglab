% STD_DATASUM - Compute portable polynomial byte checksum for STUDY measure stamps.
%
% Usage:
%   >> sumstr = std_datasum(b);
%
% Input:
%   b      - uint8 byte vector, or numeric/char array (numeric arrays other
%            than uint8 are reinterpreted as little-endian bytes).
%
% Output:
%   sumstr - char row 'nbytes-h1-h2', where nbytes is the byte length before
%            zero-padding to an even byte count, and h1, h2 are rolling hashes
%            over little-endian uint16 words w:
%              h = mod(h*r + w, p), starting from h = 0
%              h1: p = 67108859, r = 31415926
%              h2: p = 67108837, r = 27182818
%
% See also: STD_DATASTAMP, STD_CHECKSTAMP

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

function s = std_datasum(b)

if nargin < 1 || isempty(b)
  s = '0-0-0';
  return;
end

if ischar(b) || islogical(b)
  b = uint8(reshape(b, 1, []));
elseif ~isa(b, 'uint8')
  b = reshape(b, 1, []);
  [~, ~, endian] = computer;
  if endian == 'B'
    b = swapbytes(b);
  end
  b = typecast(b, 'uint8');
else
  b = reshape(b, 1, []);
end

nbytes = numel(b);
if nbytes == 0
  s = '0-0-0';
  return;
end
if mod(nbytes, 2)
  b(end+1) = 0;
end

h1 = polyhash_bytes(b, 67108859, 31415926, 1);
h2 = polyhash_bytes(b, 67108837, 27182818, 2);
s = sprintf('%.0f-%.0f-%.0f', nbytes, h1, h2);

function h = polyhash_bytes(b, p, r, slot)
persistent kCache rLCache;
L = 1024;
if isempty(kCache)
  kCache = cell(1, 2);
  rLCache = zeros(1, 2);
end
if isempty(kCache{slot})
  k = ones(1, L);
  for j = L-1:-1:1
    k(j) = mod(k(j+1) * r, p);
  end
  kCache{slot} = k;
  rLCache(slot) = mod(k(1) * r, p);
else
  k = kCache{slot};
end
rL = rLCache(slot);

nwords = numel(b) / 2;
pad = mod(-nwords, L);
firstWords = L - pad;
chunkWords = L * 1024;

h = 0;
firstBytes = 2 * firstWords;
w1 = double(b(1:2:firstBytes)) + 256 * double(b(2:2:firstBytes));
if pad > 0
  W = [zeros(pad, 1); reshape(w1, [], 1)];
else
  W = reshape(w1, L, 1);
end
h = mod(h * rL + k * W, p);

pos = firstBytes + 1;
totalBytes = numel(b);
stepBytes = 2 * chunkWords;
while pos <= totalBytes
  endPos = min(totalBytes, pos + stepBytes - 1);
  wc = double(b(pos:2:endPos)) + 256 * double(b(pos+1:2:endPos));
  W = reshape(wc, L, []);
  B = k * W;
  for j = 1:numel(B)
    h = mod(h * rL + B(j), p);
  end
  pos = endPos + 1;
end
