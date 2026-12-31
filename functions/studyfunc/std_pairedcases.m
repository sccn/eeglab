% STD_PAIREDCASES Align cluster cases for statistics only.
function [data, stats] = std_pairedcases(data, cases, stats)
rows = [cases{:}];
if ~any([rows.split]) || ~any(strcmpi({stats.condstats stats.groupstats}, 'on')) || ...
        strcmpi(stats.singletrials, 'on') || ~any(strcmpi(stats.paired, 'on'))
    return;
end
blocks = reshape(1:numel(data), size(data));
paired = strcmpi(stats.paired, 'on');
if all(paired) && numel(paired) == 2
    blocks = blocks(:);
elseif ~paired(1)
    blocks = blocks';
end
missing = {};
tooFew = false;
for b = 1:size(blocks,2)
    cells = blocks(:,b)';
    members = [cases{cells}];
    keys = unique({members.key}, 'stable');
    present = false(numel(cells), numel(keys));
    positions = zeros(size(present));
    for j = 1:numel(cells)
        [present(j,:), positions(j,:)] = ismember(keys, {cases{cells(j)}.key});
    end
    common = all(present,1);
    for i = find(~common)
        subject = members(find(strcmp(keys{i}, {members.key}), 1)).subject;
        missing{end+1} = sprintf('%s (missing cells %s)', subject, mat2str(cells(~present(:,i))));
    end
    tooFew = tooFew || nnz(common) < 2;
    for j = 1:numel(cells)
        k = cells(j);
        if isempty(data{k}), continue; end
        dim = ndims(data{k});
        if numel(cases{k}) == 1, continue; end
        subs = repmat({':'}, 1, dim-1);
        data{k} = data{k}(subs{:},positions(j,common));
    end
end
if ~isempty(missing), fprintf('Paired test excludes %s.\n', strjoin(missing, ', ')); end
if tooFew
    stats.condstats = 'off';
    stats.groupstats = 'off';
    disp('Fewer than two paired cases remain. Statistics are off.');
end
