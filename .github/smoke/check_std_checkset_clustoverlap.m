ALLEEG = [EEGep EEGep EEGep];
ALLEEG(2).icaweights = ALLEEG(2).icaweights * 1.01;
ALLEEG(3).icaweights = ALLEEG(3).icaweights * 1.02;
[STUDY, ALLEEG] = std_editset([], ALLEEG, 'name', 'clust', 'updatedat', 'off', ...
  'commands', {{'index' 1 'subject' 'S01'} {'index' 2 'subject' 'S02'} {'index' 3 'subject' 'S03'}});
STUDY = std_createclust(STUDY, ALLEEG, 'clusterind', mod(0:95, 4), 'algorithm', {'manual'});
[clean, ALLEEG] = std_checkset(STUDY, ALLEEG);

% 1. Clean clustered STUDY
S = clean;
out = evalc('[S2, A2] = std_checkset(S, ALLEEG);');
assert(isempty(strfind(out, 'share')));
assert(isequaln(S, S2) && isequaln(ALLEEG, A2));

% 2. Duplicate component across two sibling clusters
S = clean;
S.cluster(4).sets(:, end+1) = S.cluster(3).sets(:, 2);
S.cluster(4).comps(end+1) = S.cluster(3).comps(2);
out = evalc('[S2, A2] = std_checkset(S, ALLEEG);');
msg2 = 'Warning: clusters 3 (Cls 3) and 4 (Cls 4) share 1 component(s), for example component 6 of dataset 1';
assert(length(strfind(out, 'Warning:')) == 1);
assert(length(strfind(out, 'share')) == 1);
assert(~isempty(strfind(out, msg2)));
assert(isempty(strtrim(strrep(out, msg2, ''))));
assert(isequaln(S, S2) && isequaln(ALLEEG, A2));

% 3. Merged cluster (parent and child share components by design)
mrg = std_mergeclust(clean, ALLEEG, [3 4], 'Merged');
S = mrg;
out = evalc('S2 = std_checkset(S, ALLEEG);');
assert(isempty(strfind(out, 'share')));
assert(isequaln(S, S2));

% 4. Sources of a merge are still checked against each other
S = mrg;
S.cluster(4).sets(:, end+1) = S.cluster(3).sets(:, 2);
S.cluster(4).comps(end+1) = S.cluster(3).comps(2);
out = evalc('S2 = std_checkset(S, ALLEEG);');
assert(length(strfind(out, 'Warning:')) == 1);
assert(length(strfind(out, 'share')) == 1);
assert(~isempty(strfind(out, msg2)));
assert(isempty(strtrim(strrep(out, msg2, ''))));
assert(isequaln(S, S2));

% 5. Cluster of a cluster, then duplicate between subclusters
sub = clean;
sub.etc.preclust.clustlevel = 4;
sub.etc.preclust.preclustdata = [];
sub = std_createclust(sub, ALLEEG, 'clusterind', mod(0:23, 2)+1, 'name', 'Sub', 'algorithm', {'manual'});
S = sub;
out = evalc('S2 = std_checkset(S, ALLEEG);');
assert(isempty(strfind(out, 'share')));
assert(isequaln(S, S2));

S = sub;
S.cluster(7).sets(:, end+1) = S.cluster(6).sets(:, 1);
S.cluster(7).comps(end+1) = S.cluster(6).comps(1);
out = evalc('S2 = std_checkset(S, ALLEEG);');
msg5 = 'Warning: clusters 6 (Sub 6) and 7 (Sub 7) share 1 component(s), for example component 3 of dataset 1';
assert(length(strfind(out, 'Warning:')) == 1);
assert(length(strfind(out, 'share')) == 1);
assert(~isempty(strfind(out, msg5)));
assert(isempty(strtrim(strrep(out, msg5, ''))));
assert(isequaln(S, S2));

% 6. Two levels: merge of subclusters shares components with grandparent Cls 4
sub2 = std_mergeclust(sub, ALLEEG, [6 7], 'Merged');
S = sub2;
out = evalc('S2 = std_checkset(S, ALLEEG);');
assert(isempty(strfind(out, 'share')));
assert(isequaln(S, S2));

% 7. Outlier cluster sharing a component with another cluster
S = clean;
S.cluster(3).sets(:, end+1) = S.cluster(2).sets(:, 1);
S.cluster(3).comps(end+1) = S.cluster(2).comps(1);
out = evalc('S2 = std_checkset(S, ALLEEG);');
msg7 = 'Warning: clusters 2 (outlier 2) and 3 (Cls 3) share 1 component(s), for example component 1 of dataset 1';
assert(length(strfind(out, 'Warning:')) == 1);
assert(length(strfind(out, 'share')) == 1);
assert(~isempty(strfind(out, msg7)));
assert(isempty(strtrim(strrep(out, msg7, ''))));
assert(isequaln(S, S2));

% 8. Extra NaN row in sets, missing parent field, and single parent cluster
S = clean;
for k = 2:length(S.cluster)
  S.cluster(k).sets(2, :) = NaN;
end
out = evalc('S2 = std_checkset(S, ALLEEG);');
assert(isempty(strfind(out, 'share')));
assert(isequaln(S, S2));

S = clean;
S.cluster = rmfield(S.cluster, 'parent');
out = evalc('S2 = std_checkset(S, ALLEEG);');
assert(isempty(strfind(out, 'share')));
assert(isequaln(S, S2));

S = clean;
S.cluster = S.cluster(1);
out = evalc('S2 = std_checkset(S, ALLEEG);');
assert(isempty(strfind(out, 'share')));
assert(isequaln(S, S2));

% 9. Shared ICA across two datasets counts twice, and pair order is by (i, j)
S = clean;
for k = [2 3 4 5]
  S.cluster(k).sets(2, :) = NaN;
end
S.cluster(2).sets(:, end+1) = [1; 3];
S.cluster(2).comps(end+1) = 99;
S.cluster(4).sets(:, end+1) = [1; 3];
S.cluster(4).comps(end+1) = 99;
S.cluster(5).sets(:, end+1) = S.cluster(2).sets(:, 1);
S.cluster(5).comps(end+1) = S.cluster(2).comps(1);
S.cluster(4).sets(:, end+1) = S.cluster(3).sets(:, 2);
S.cluster(4).comps(end+1) = S.cluster(3).comps(2);
out = evalc('[S2, A2] = std_checkset(S, ALLEEG);');
p24 = strfind(out, 'Warning: clusters 2 (outlier 2) and 4 (Cls 4) share 2 component(s), for example component 99 of dataset 1');
p25 = strfind(out, 'Warning: clusters 2 (outlier 2) and 5 (Cls 5) share 1 component(s), for example component 1 of dataset 1');
p34 = strfind(out, msg2);
assert(numel(p24) == 1 && numel(p25) == 1 && numel(p34) == 1);
assert(p24 < p25 && p25 < p34);
assert(isequaln(S, S2) && isequaln(ALLEEG, A2));
