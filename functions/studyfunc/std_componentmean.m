% STD_COMPONENTMEAN Average split subjects in the units of the supplied data.
% Keep the first slice of each group as the index for its trial metadata.
function [data, cases, keep, events] = std_componentmean(data, cases, dim, events)
subs = repmat({':'}, 1, dim-1);
keep = cell(size(cases));
for k = 1:numel(cases)
    rows = cases{k};
    first = true(1, numel(rows));
    for j = find([rows.split])
        if ~first(j), continue; end
        group = find(strcmp(rows(j).subject, {rows.subject}));
        first(group(2:end)) = false;
        rows(j).key = rows(j).subject;
        rows(j).comps = [rows(group).comps];
        rows(j).columns = [rows(group).columns];
        data{k}(subs{:},j) = mean(data{k}(subs{:},group), dim);
        if nargin > 3 && ~isempty(events) && ~isempty(events{k})
            events{k}(:,j) = mean(events{k}(:,group), 2);
        end
    end
    keep{k} = find(first);
    if isempty(rows), continue; end
    cases{k} = rows(first);
    data{k} = data{k}(subs{:},first);
    if nargin > 3 && ~isempty(events) && ~isempty(events{k})
        events{k} = events{k}(:,first);
    end
end
