function rows=p3_collect_selection_rows(prefix,blocks,ch)
% One append preserves original channel/pixel/layer order and prior channels.
assert(iscell(prefix)&&size(prefix,2)==14,'P3:SelectionRows','Expected 14-column prefix');
has_rows=~cellfun('isempty',blocks);
if ~any(has_rows),rows=prefix;return;end
packed=vertcat(blocks{has_rows});
assert(iscell(packed)&&size(packed,2)==13,'P3:SelectionRows','Expected 13-column pixel blocks');
channel_rows=[num2cell(ch*ones(size(packed,1),1)) packed];
rows=[prefix;channel_rows];
end
