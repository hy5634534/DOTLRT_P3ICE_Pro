function HV=liquid_scene_native(t,pin,ids,C,j)
% Identical dispatch to the reviewed small-sample candidate, including actual sidebands.
sf=zeros(9,3);
for a=1:9
    ang=(a-1)*10;[~,r]=calcemis(C.frs(j),ang,0,1,[t.tsk C.f5],[t.u10 t.v10],t.sss);sf(a,:)=[ang r(1) r(2)];
end
args={C.orbit,t.zen,1,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm};
if strcmp(C.path,'HG'),args=[args {0}];
else
    setenv('P3_SOFTMIE_CACHE_DIR',C.mie_cache_root);
    args=[args {C.scf,1,pin,1,C.frequency_lut{j},C.frequency_gcorr{j},[1 0 0 1],C.sel_map,ids}];
end
args{end+1}=t.liquid_parameters;
if strcmp(C.liquid_mode,'joint')
    HV=reshape(mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_JOINT_V1(args{:}),1,2);
else
    HV=reshape(mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1(args{:}),1,2);
end
assert(all(isfinite(HV)&HV>0&HV<400),'P3:InvalidTB','Invalid liquid trial brightness');
end
