Xica = double(EEG.data(1:8, 1:2000));
Xavg = Xica - repmat(mean(Xica, 1), 8, 1);
td = tempname;
mkdir(td);
rtxt = fileread(which('runica'));
rtxt = strrep(rtxt, '= runica(data,varargin)', '= runica_flip(data,varargin)');
rtxt = strrep(rtxt, '[PCV,PCD] = eig(PCout);', '[PCV,PCD] = eig(PCout); PCV = PCV * diag([1 -1 -1 1 -1 1 -1 -1]);');
assert(~isempty(strfind(rtxt, 'PCV = PCV * diag')));
rfid = fopen(fullfile(td, 'runica_flip.m'), 'w');
fwrite(rfid, rtxt);
fclose(rfid);
addpath(td);
original = cell(2, 7);
flipped = cell(2, 7);
inputs = {Xica, Xavg};
nPC = [4 7];
for k = 1:2
  opts = {'pca', nPC(k), 'extended', 1, 'maxsteps', 15, 'verbose', 'off'};
  [original{k, :}] = runica(inputs{k}, opts{:});
  [flipped{k, :}] = runica_flip(inputs{k}, opts{:});
end
rmpath(td);
delete(fullfile(td, 'runica_flip.m'));
rmdir(td);
assert(isequal(original, flipped));
for k = 1:2
  maps = pinv(original{k, 1} * original{k, 2});
  for ic = 1:nPC(k)
    wc = maps(:, ic);
    if abs(sum(wc)) > 0.3 * sum(abs(wc))
      assert(sum(wc) > 0);
    else
      [~, ix] = max(abs(wc));
      assert(wc(ix) >= 0);
    end
  end
end
[~,~,~,~,~,~,apa] = runica(Xica, 'pca', 4, 'posact', 'on', 'maxsteps', 15, 'verbose', 'off');
assert(all(max(apa, [], 2) == max(abs(apa), [], 2)));
