function [tbv,native_calls,hits,entries]=p3_sealand_cached_brightness(t,p3in,ids,C)
% Share the H/V output of one native call across channels and equal schemes.
tbv=nan(1,numel(C.frs));native_calls=0;hits=0;entries=cell(1,numel(C.frs));
memory_only=isfield(C,'memory_seed');
if strcmp(C.path,'HG'),ice=[];
else,ice=p3_effective_ice_key(t.atm,p3in,ids,C.physics_mode,C.sel_map);end
for j=1:numel(C.frs)
    surface=struct('type',t.surface.type,'model',t.surface.identity,'month',t.surface.month, ...
        'height_m',t.surface.height_m,'temperature',t.tsk,'reflectance',t.surface.table);
    if t.surface.type==1,surface.wind_and_salt=[t.u10 t.v10 t.sss];end
    signature=struct('schema',2,'code_inputs',C.cache_identity,'kernel',C.kernel_hashes{j}, ...
        'optics',C.optical_hashes{j},'orbit',C.orbit,'zen',t.zen,'freq',C.frs(j), ...
        'streams',C.ns,'surface_angles',C.nsa,'nz',C.nz,'scf',C.scf, ...
        'surface',surface,'atm',t.atm,'ice',ice);
    key=p3_hash_value(signature);HV=[];hit=false;
    if C.use_tb_cache
        if memory_only
            hit=isKey(C.memory_seed,key);if hit,HV=C.memory_seed(key);end
        else
            [HV,hit]=p3_tb_cache('get',C.tb_cache_root,key);
        end
    end
    if hit,hits=hits+1;
    else
        HV=p3_sealand_rt_native(t,p3in,ids,C,j);
        native_calls=native_calls+1;
        assert(all(isfinite(HV))&&all(HV>0&HV<400),'P3:InvalidTB','Nonphysical H/V output');
        if C.use_tb_cache
            if memory_only
                entries{j}=struct('key',key,'HV',HV);
            else
                p3_tb_cache('put',C.tb_cache_root,key,HV);
            end
        end
    end
    tbv(j)=HV(C.pol_index);
end
end
