function value=p3_clone_reference(value)
% Resolve historical project paths against this independent clone only.
% Stored JSON/MAT provenance stays byte-identical; no original-file fallback.
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
originals={fullfile(fileparts(pdir),'DOTLRT_P3ICE_Integrated'), ...
    fullfile(fileparts(pdir),'DOTLRT_P3ICE_IntegratedV2')};
if ischar(value)&&isrow(value)
    for k=1:numel(originals)
        if strcmp(value,originals{k})||startsWith(value,[originals{k} filesep])
            value=[pdir value(numel(originals{k})+1:end)];
            break;
        end
    end
elseif isstring(value)
    for k=1:numel(value),value(k)=string(p3_clone_reference(char(value(k))));end
elseif iscell(value)
    for k=1:numel(value),value{k}=p3_clone_reference(value{k});end
elseif isstruct(value)
    fields=fieldnames(value);
    for k=1:numel(value)
        for j=1:numel(fields)
            value(k).(fields{j})=p3_clone_reference(value(k).(fields{j}));
        end
    end
end
end
