function [value,hit]=p3_tb_cache(action,root,key,value)
% Content-addressed H/V brightness only, independent of observation masks.
folder=fullfile(root,key(1:2));file=fullfile(folder,[key '.mat']);hit=false;
if strcmp(action,'get')
    value=[];if ~isfile(file),return;end
    q=load(file,'entry');e=q.entry;
    assert(strcmp(e.key,key)&&strcmp(e.digest,p3_hash_value(e.HV)), ...
        'P3:TBCacheCorrupt','Invalid brightness cache %s',file);
    assert(isequal(size(e.HV),[1 2])&&all(isfinite(e.HV))&&all(e.HV>0&e.HV<400));
    value=e.HV;hit=true;return;
end
assert(strcmp(action,'put'));
if isfile(file)
    [old,~]=p3_tb_cache('get',root,key);assert(isequaln(old,value),'P3:TBCacheConflict','Same inputs produced different H/V');return;
end
if ~isfolder(folder),mkdir(folder);end
entry=struct('key',key,'HV',value,'digest',p3_hash_value(value));
tmp=[tempname(folder) '.mat'];guard=onCleanup(@()cleanup(tmp));
save(tmp,'entry','-v7');
% Concurrent writers contain identical deterministic payloads. Atomic rename
% exposes complete files only; no other run's checkpoints are touched.
[ok,msg]=movefile(tmp,file,'f');assert(ok,'P3:TBCacheSave','%s',msg);
end
function cleanup(file)
if isfile(file),delete(file);end
end
