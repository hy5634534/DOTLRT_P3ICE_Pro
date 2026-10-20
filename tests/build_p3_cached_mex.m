function artifact=build_p3_cached_mex(mex_name,ice_source)
% Reproducible new-name build. Never writes original source modules or MEX.
pdir=fileparts(fileparts(mfilename('fullpath')));
target=fullfile(pdir,'mex',[mex_name '.' mexext]);
assert(~isfile(target),'P3:ExistingMex','Refusing to overwrite %s',target);
if nargin<2,ice_source='hydrometeor_P3_psd.f90';end
names={'mex_matlab_mrt.F','variables.f90','Mie_phase.f90','softmie_lut_disk_v1.f90','mrt.f90', ...
    'absh2o.f90','absn2.f90','calc_fbw_temp_weight_scat.f90','calc_mon_temp_weight_scat_shared.f90', ...
    'calc_passband_freq.f90','calc_tot_ext.f90','calcprofile.f90','cld_ext_abs_g_Mie.f90', ...
    'configure.f90','core95.f90','d3lec.f90','do_tb_gvh94.f90','fresnel_refl.f90','gaussj.f90', ...
    'get_instr_spec.f90','hydro_master_derivatives.f90','jacobi.f90','kirchoff_ocean_refl.f90', ...
    'o2abs.f90','ocean_refl.f90','output.f90','rd.f90','rf.f90','trap_integral.f90','Dtb94.f90', ...
    'GeoJacobian.f90','Hg_phmat.f90','Jacobian.f90','RT_Jacobian.f90','GetProfile.f90', ...
    'Tb94.f90','gaussq.f90',ice_source,'bhmie.f'};
addpath(fullfile(pdir,'functions'));
scratch=tempname(fullfile(pdir,'scratch'));mkdir(scratch);
cwd=pwd;guard=onCleanup(@()cd(cwd));
hashes=cell(numel(names),2);
for i=1:numel(names)
    src=fullfile(pdir,'src',names{i});copyfile(src,fullfile(scratch,names{i}));
    hashes(i,:)={names{i},p3_file_md5(src)};
end
cd(scratch);
args=[{'-compatibleArrayDims','-outdir',fullfile(pdir,'mex'),'-output',mex_name},names];
disp(mex.getCompilerConfigurations('Fortran','Selected'));
mex(args{:});
artifact=struct('target',target,'md5',p3_file_md5(target),'sources',{hashes}, ...
    'args',{args},'build_dir',scratch,'matlab_version',version,'built',datestr(now,30));
save(fullfile(pdir,'logs',[mex_name '_build.mat']),'artifact');
fprintf('P3_MEX_BUILD_PASS %s md5=%s\n',target,artifact.md5);
end
