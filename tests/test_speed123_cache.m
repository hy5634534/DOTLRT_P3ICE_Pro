function report=test_speed123_cache()
% Real native checks: H/V, no-ice schemes, equal/different MPH/S3 habits.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
p3_assert_speed123_assets(pdir);F=all_frequency_fixture();
name='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1';md5=p3_file_md5(fullfile(pdir,'mex',[name '.mexa64']));
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);
C=struct('path','MPH','physics_mode','MPH','sel_map',F.sel,'frs',89,'pol_index',2, ...
    'frequency_backend',{{name}},'kernel_hashes',{{md5}},'optical_hashes',{{p3_hash_value({F.L4.habit_lut,F.L4.gcorr_lut,F.sel})}}, ...
    'cache_identity','speed123_cache_test_v1','orbit',407,'ns',8,'nsa',9,'nz',60,'scf',0,'f5',F.f5, ...
    'frequency_lut',{{F.L4.habit_lut}},'frequency_gcorr',{{F.L4.gcorr_lut}}, ...
    'tb_cache_root',fullfile(work,'cache'),'mie_cache_root',fullfile(pdir,'scratch','softmie_tables_v1',md5),'use_tb_cache',true);
t=task(F,2);pin=F.p3in{2};ids=F.ids{2};
[v,n,h]=p3_cached_brightness(t,pin,ids,C);assert(n==1&&h==0);
C.pol_index=1;[hor,n,h]=p3_cached_brightness(t,pin,ids,C);assert(n==0&&h==1);
assert(hor~=v,'P3:PolarizationFixture','Use a column with distinct H/V brightness');
C.use_tb_cache=false;[direct_h,n,h]=p3_cached_brightness(t,pin,ids,C);assert(n==1&&h==0&&isequaln(hor,direct_h));
C.pol_index=2;direct_v=p3_cached_brightness(t,pin,ids,C);assert(isequaln(v,direct_v));
% Forcing MPH IDs to the frozen S3 rule is a controlled equivalence fixture.
zero_ids=zeros(60,1);C.use_tb_cache=true;C.physics_mode='S3';
[s3,n,h]=p3_cached_brightness(t,pin,zero_ids,C);assert(n==1&&h==0);
k=p3_effective_ice_key(t.atm,pin,zero_ids,'S3',F.sel);rule_ids=k.seg4_effective;
C.physics_mode='MPH';[same,n,h]=p3_cached_brightness(t,pin,rule_ids,C);assert(n==0&&h==1&&isequaln(s3,same));
C.use_tb_cache=false;native_same=p3_cached_brightness(t,pin,rule_ids,C);assert(isequaln(s3,native_same));
% A changed effective habit MUST miss, as must changed geometry/surface/air.
different=rule_ids;active=find(t.atm(:,7)>0,1);different(active)=1+mod(rule_ids(active),9);
assert(~isequaln(k,p3_effective_ice_key(t.atm,pin,different,'MPH',F.sel)));
C.use_tb_cache=true;[~,n,h]=p3_cached_brightness(t,pin,different,C);assert(n==1&&h==0);
t2=t;t2.zen=t.zen+.001;[~,n,h]=p3_cached_brightness(t2,pin,ids,C);assert(n==1&&h==0);
t2=t;t2.tsk=t.tsk+.001;[~,n,h]=p3_cached_brightness(t2,pin,ids,C);assert(n==1&&h==0);
t2=t;t2.atm(2,2)=t2.atm(2,2)+.001;[~,n,h]=p3_cached_brightness(t2,pin,ids,C);assert(n==1&&h==0);
% Clear ice columns share all three schemes; cloud/rain remain unchanged.
t=task(F,4);pin=F.p3in{4};ids=F.ids{4};assert(all(t.atm(2:end,7)==0));
modes={'MPH','S1','S3'};tb=zeros(1,3);
for m=1:3
    C.physics_mode=modes{m};C.use_tb_cache=true;[tb(m),n,h]=p3_cached_brightness(t,pin,ids,C);
    assert(n==(m==1)&&h==(m~=1));
    C.use_tb_cache=false;direct=p3_cached_brightness(t,pin,ids,C);assert(isequaln(tb(m),direct));
end
assert(all(tb==tb(1)));
report=struct('passed',true,'max_delta_K',0,'HV_reuse_bitwise',true,'no_ice_three_modes_bitwise',true, ...
    'same_effective_habits_bitwise',true,'changed_habits_geometry_surface_atmosphere_miss',true, ...
    'brightness_only_no_Jacobian_claim',true,'production_remains_paused',true);
file=fullfile(pdir,'results','speed123_cache_v1.json');assert(~isfile(file));
fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SPEED123_CACHE_PASS H/V + 3-mode no-ice + equal-habit reuse all bitwise, changed inputs miss\n');
end
function t=task(F,k)
fv=F.columns(k,1);li=F.columns(k,2);a=F.ap;
t=struct('zen',F.observation.obs.Zen(fv,li),'tsk',a{14}(fv,li),'u10',a{12}(fv,li), ...
    'v10',a{13}(fv,li),'sss',a{19}(fv,li),'atm',F.atmosphere{k});
end
