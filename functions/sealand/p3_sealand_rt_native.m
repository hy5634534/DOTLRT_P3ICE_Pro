function [HV,native_seconds]=p3_sealand_rt_native(t,p3in,ids,C,j)
% Shared real native path, without brightness-cache access. Both H and V return.
orbit=C.orbit;
if t.surface.type==1
    sf=zeros(9,3);
    for a=1:9
        ang=(a-1)*10;
        [~,r]=calcemis(C.frs(j),ang,0,1,[t.tsk C.f5],[t.u10 t.v10],t.sss);
        sf(a,:)=[ang r(1) r(2)];
    end
else
    assert(t.surface.type==2&&t.surface.valid,'SeaLand:InvalidSurface','Unsupported land surface');
    sf=t.surface.table(:,:,j);
    orbit=orbit-t.surface.height_m/1000;
    assert(orbit>max(t.atm(:,1)),'SeaLand:ObserverHeight','Observer must be above the atmospheric column');
    assert(isequal(size(sf),[9 3])&&all(isfinite(sf(:)))&&all(sf(:,2:3)>=0&sf(:,2:3)<=1,'all'), ...
        'SeaLand:SurfaceReflectance','Invalid polarized reflectance table');
end
if strcmp(C.path,'HG')
    clock=tic;
    % The accepted TB-only kernel retains HG with scf=0 and the original liquid PSD.
    fn=str2func(C.low_mex);
    HV=reshape(fn(orbit,t.zen,1,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm,0),1,2);
    native_seconds=toc(clock);
else
    setenv('P3_SOFTMIE_CACHE_DIR',C.mie_cache_root);
    hf=1;flags=[1 0 0 1];
    if strcmp(C.physics_mode,'S1'),hf=0;flags=[0 0 0 0];
    elseif strcmp(C.physics_mode,'S3'),flags=[1 0 0 0];end
    kernel=C.frequency_backend{j};fn=str2func(kernel);
    args={orbit,t.zen,1,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm, ...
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
