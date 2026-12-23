data = squeeze(EEGep.data(1, :, 1:10));
tlim = [EEGep.xmin EEGep.xmax]*1000;
short = data(1:136, :);
tshort = [EEGep.times(1) EEGep.times(136)];
shortArgs = {short, EEGep.srate, 'tlimits', tshort, 'cycles', [3 0.8], 'verbose', 'off'};
fullArgs = {data, EEGep.srate, 'tlimits', tlim, 'cycles', [3 0.8]};
duplicateArgs = {fullArgs{:}, 'freqs', [4 64], 'timesout', [220 240 241 270]};

% A 3 Hz wavelet is too long for the short epoch.
message = '';
try
  timefreq(shortArgs{:}, 'freqs', [3 64]);
catch err
  message = err.message;
end
assert(strcmp(message, 'Not enough data points, reduce the window size or raise the lowest frequency'));

% Explicit times take a different error path.
message = '';
try
  timefreq(shortArgs{:}, 'freqs', [3 64], 'timesout', [-600 -500]);
catch err
  message = err.message;
end
assert(strcmp(message, 'No time points. Reduce time window or raise the minimum frequency.'));

% Raising the lowest frequency to 4 Hz makes the window fit.
[~, ~, times] = timefreq(shortArgs{:}, 'freqs', [4 64]);
assert(~isempty(times) && numel(unique(times)) == numel(times));

% 240 and 241 ms map to the same sample. Keep both columns and warn once.
output = evalc('[tf, ~, times] = timefreq(duplicateArgs{:}, ''verbose'', ''on'');');
assert(max(abs(times - [218.75 242.1875 242.1875 273.4375])) < 1e-9);
assert(size(tf, 2) == 4 && isequal(tf(:, 2, :), tf(:, 3, :)));
assert(numel(strfind(output, 'Warning: duplicate output times are kept')) == 1);

% Quiet mode suppresses the warning.
output = evalc('tf = timefreq(duplicateArgs{:}, ''verbose'', ''off'');');
assert(isempty(strfind(output, 'duplicate')));

% The default output grid has no duplicates.
output = evalc('[~, ~, times] = timefreq(fullArgs{:}, ''freqs'', [3 64], ''verbose'', ''on'');');
assert(numel(times) == 200 && numel(unique(times)) == 200);
assert(isempty(strfind(output, 'duplicate')));
