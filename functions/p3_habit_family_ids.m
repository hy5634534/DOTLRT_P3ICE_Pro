function ids=p3_habit_family_ids(arts_ids,family)
% Experiment families retain the original global IDs and original tie order.
arts_ids=arts_ids(:)';
if ~strcmp(family,'all')
    assert(numel(arts_ids)==34,'P3:HabitFamily','Family experiments require the ARTS34 bank');
end
switch family
    case 'all',ids=1:numel(arts_ids);return;
    case 'G9',ids=1:9;
    case 'G16',ids=sort([1:9 find(ismember(arts_ids,[17 19 23 26 30 32 34]))]);
    case 'G27',ids=sort([1:9 find(~ismember(arts_ids,[17 19 23 26 30 32 34])&(1:34)>9)]);
    otherwise,error('P3:HabitFamily','Unsupported experiment family: %s',family);
end
assert(numel(arts_ids)==34&&numel(ids)==str2double(family(2:end)) ...
    &&isequal(ids(1:9),1:9),'P3:HabitFamily','Family requires the verified ARTS34 mapping');
end
