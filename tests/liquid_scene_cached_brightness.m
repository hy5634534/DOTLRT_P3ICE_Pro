function [tbv,calls,hits,entries]=liquid_scene_cached_brightness(t,pin,ids,C)
% Same H/V sharing, with the liquid representation explicitly included in the key.
if strcmp(C.liquid_mode,'control')
    [tbv,calls,hits,entries]=p3_cached_brightness(t,pin,ids,C);return
end
if strcmp(C.path,'HG'),ice=[];else,ice=p3_effective_ice_key(t.atm,pin,ids,C.physics_mode,C.sel_map);end
tbv=nan(1,numel(C.frs));calls=0;hits=0;entries=cell(size(tbv));
for j=1:numel(C.frs)
    signature=struct('schema',71,'code_inputs',C.cache_identity,'kernel',C.kernel_hashes{j}, ...
        'optics',C.optical_hashes{j},'orbit',C.orbit,'zen',t.zen,'freq',C.frs(j), ...
        'streams',C.ns,'surface_angles',C.nsa,'nz',C.nz,'scf',C.scf, ...
        'surface',[t.tsk t.u10 t.v10 t.sss],'atm',t.atm,'ice',ice, ...
        'liquid_mode',C.liquid_mode,'liquid_parameters',t.liquid_parameters);
    key=p3_hash_value(signature);hit=C.use_tb_cache&&isKey(C.memory_seed,key);
    if hit,HV=C.memory_seed(key);hits=hits+1;
    else
        HV=liquid_scene_native(t,pin,ids,C,j);calls=calls+1;
        if C.use_tb_cache,entries{j}=struct('key',key,'HV',HV);end
    end
    tbv(j)=HV(C.pol_index);
end
end
