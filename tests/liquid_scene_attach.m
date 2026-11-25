function [tasks,audit]=liquid_scene_attach(tasks,D,grp,mode)
% One in-memory liquid preparation per geometry, independent of channel QC.
persistent cache
assert(ismember(mode,{'control','rain','cloud','joint'}));
if strcmp(mode,'control'),audit=struct('mode',mode);return;end
key=p3_hash_value({D.identity,grp,mode,cellfun(@(t)[t.fv t.li t.lat t.lon],tasks,'UniformOutput',false)});
if isempty(cache),cache=containers.Map('KeyType','char','ValueType','any');end
if isKey(cache,key)
    q=cache(key);L=q.L;audit=q.audit;
else
    np=numel(tasks);L=cell(np,1);model_ok=false(np,1);
    for i=1:np
        t=tasks{i};model_ok(i)=all(isfinite(t.atm(:)))&&all(isfinite([t.lat t.lon]))&&all(t.atm(2:end,3)>0);
        L{i}=zeros(60,4);
    end
    ix=find(model_ok);assert(~isempty(ix));
    input=struct('mode',mode);
    if ismember(mode,{'rain','joint'}),[nr,input]=liquid_psd_input(D,tasks(ix));
    else,nr=repmat({zeros(60,1)},numel(ix),1);end
    max_mass=0;max_number=0;limited=0;
    for k=1:numel(ix)
        i=ix(k);[L{i},r]=liquid_psd_parameters(tasks{i}.atm,nr{k},mode);
        max_mass=max(max_mass,r.mass_relative_error);max_number=max(max_number,r.number_relative_error);
        limited=limited+numel(r.limited_layers);
    end
    audit=struct('mode',mode,'group',grp,'columns',np,'model_valid_columns',numel(ix), ...
        'mass_relative_error',max_mass,'number_relative_error',max_number,'limited_layers',limited,'input',input);
    cache(key)=struct('L',{L},'audit',audit);
    fprintf('LIQUID_SCENE_INPUT_PASS mode=%s group=%d columns=%d model_valid=%d mass_rel=%.12g limited=%d\n',mode,grp,np,numel(ix),max_mass,limited);
end
for i=1:numel(tasks),tasks{i}.liquid_parameters=L{i};end
end
