function [HV,native_seconds]=p3_rt_native(t,p3in,ids,C,j)
% Shared real native path, without brightness-cache access. Both H and V return.
sf=zeros(9,3);
for a=1:9
    ang=(a-1)*10;
    [~,r]=calcemis(C.frs(j),ang,0,1,[t.tsk C.f5],[t.u10 t.v10],t.sss);
    sf(a,:)=[ang r(1) r(2)];
end
if isfield(C,'cloud_psd')&&strcmp(C.cloud_psd,'gamma')
    args={C.orbit,t.zen,1,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm};
    if strcmp(C.path,'HG'),args=[args {0}];
    else
        setenv('P3_SOFTMIE_CACHE_DIR',C.mie_cache_root);
        args=[args {C.scf,1,p3in,1,C.frequency_lut{j},C.frequency_gcorr{j},[1 0 0 1],C.sel_map,ids}];
    end
    args{end+1}=t.cloud_gamma_parameters;
    clock=tic;HV=reshape(mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1(args{:}),1,2);
    native_seconds=toc(clock);
elseif strcmp(C.path,'HG')
    clock=tic;
    o=p3_low_hg_rt(C.orbit,t.zen,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm);
    native_seconds=toc(clock);HV=reshape(o{1},1,2);
else
    setenv('P3_SOFTMIE_CACHE_DIR',C.mie_cache_root);
    hf=1;flags=[1 0 0 1];
    if strcmp(C.physics_mode,'S1'),hf=0;flags=[0 0 0 0];
    elseif strcmp(C.physics_mode,'S3'),flags=[1 0 0 0];end
    kernel=C.frequency_backend{j};fn=str2func(kernel);
    args={C.orbit,t.zen,1,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm, ...
        C.scf,1,p3in,hf,C.frequency_lut{j},C.frequency_gcorr{j},flags,C.sel_map,ids};
    clock=tic;
    if startsWith(kernel,'mex_matlab_mrt_P3ICE_TBONLY_')
        HV=reshape(fn(args{:}),1,2);
    else
        o=cell(1,8);[o{:}]=fn(args{:});HV=reshape(o{1},1,2);
    end
    native_seconds=toc(clock);
end
assert(all(isfinite(HV))&&all(HV>0&HV<400),'P3:InvalidTB','Nonphysical H/V output');
end
