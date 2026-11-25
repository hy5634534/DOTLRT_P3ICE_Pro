function report=test_seg2_id1_expanded(folder)
% Five columns per geometry, fixed whole-scene seg4 IDs, serial real RT.
assert(strcmp(getenv('P3_SEG2_ID1_EXPERIMENT_APPROVED'),'1'),'P3:Seg2ID1Approval','Approval required');
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
assert(isempty(gcp('nocreate')));maxNumCompThreads(1);assert(~isfolder(folder));mkdir(folder);
fixture=fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat');
q=load(fixture,'F','hv');
Q=load(fullfile(pdir,'results','seg2_optical_contributions_20261114_v1','diagnostic_inputs.mat'));
baseline=fullfile(fileparts(pdir),'data','snow_sea','20240113_1844_1150to1250', ...
    'DOTLRT_TB_20240113_1844_1150to1250_MPH_G16_CloudGamma.mat');
B=load(baseline,'freeze','meta_out','TbMap_raw','valid_mask_raw', ...
    'Lat_MWRI_imag','Long_MWRI_imag','Lat_MWRI_sound','Long_MWRI_sound');
D=B.meta_out.source_meta.descriptor;assert(strcmp(D.identity,q.F.D.identity)&&B.meta_out.nfail==0);
kernel=fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64');
assert(strcmp(p3_file_md5(kernel),'04214e5df992a3cb503b6ed10a3a0663'));
assert(strcmp(which('mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1'),kernel));
identity=struct('fixture_md5',p3_file_md5(fixture),'baseline_md5',p3_file_md5(baseline), ...
    'kernel_md5',p3_file_md5(kernel),'driver_md5',p3_file_md5([mfilename('fullpath') '.m']));
tasks=cell(2,5);valid=false(26,5);max_input=0;max_surface=0;
for grp=1:2
    a=Q.(sprintf('group%d',grp));
    if grp==1,lat=B.Lat_MWRI_imag;lon=B.Long_MWRI_imag;path='/S1/Geolocation/Sensor_Zenith';
    else,lat=B.Lat_MWRI_sound;lon=B.Long_MWRI_sound;path='/S2/Geolocation/Sensor_Zenith';end
    ix=sub2ind(size(lat),a.fov,a.line);A=p3_scene_wrf_pixels(D,lat(ix),lon(ix));ap=A.ap;
    ai=DOTLRT_atmosphere_inputs(D.scene,D.slc,ap{2},ap{4},ap{5},ap{6},ap{7}, ...
        ap{9},ap{10},ap{22},ap{8},ap{11},ap{1},ap{14},'snow_sea',0);
    actual=reshape(ai,5,60,9);err=max(abs(actual-a.atm),[],'all');max_input=max(max_input,err);assert(err<=1e-12);
    zen=double(h5read(D.hdf,path))*.01;offset=str2double(extractBefore(D.slc,'to'));
    groups=B.freeze.choice_groups;k=find([groups.group]==grp & strcmp({groups.path},'MPH'));assert(isscalar(k));saved=groups(k);
    for i=1:5
        j=find(saved.fov==a.fov(i) & saved.line==a.line(i));assert(isscalar(j));
        assert(isequal(double(saved.seg4ids(:,j)),double(a.ids(:,i))) && saved.valid(j));
        atm=reshape(a.atm(i,:,:),60,9);L=p3_cloud_gamma_parameters(atm);
        t=struct('fv',a.fov(i),'li',a.line(i),'zen',zen(a.fov(i),offset+a.line(i)), ...
            'atm',atm,'tsk',ap{14}(i),'u10',ap{12}(i),'v10',ap{13}(i),'sss',ap{19}(i), ...
            'cloud_gamma_parameters',L);
        tasks{grp,i}=t;
        if i<=3
            ch=9;if grp==2,ch=23;end
            old=q.F.groups{ch}.tasks{i};
            e=max(abs([t.zen t.tsk t.u10 t.v10 t.sss]-[old.zen old.tsk old.u10 old.v10 old.sss]));
            max_surface=max(max_surface,e);assert(e<=1e-12);
        end
    end
    clear A ap ai actual;
    fprintf('SEG2_ID1_EXPANDED_INPUT group=%d columns=5 atm_error=%.12g surface_error=%.12g\n',grp,max_input,max_surface);
end
hv=nan(26,5,2,2);seconds=zeros(1,2);calls=zeros(1,2);max_control=0;max_fixture=0;
cwd=pwd;guard=onCleanup(@()cd(cwd));cd(folder);
oldroot=getenv('P3_SOFTMIE_CACHE_DIR');rootguard=onCleanup(@()setenv('P3_SOFTMIE_CACHE_DIR',oldroot));
for mode=1:2
    if mode==2,assert(max_control<=1e-8 && max_fixture<=1e-8);end
    for ch=1:26
        grp=1+(ch>=11);a=Q.(sprintf('group%d',grp));C=q.F.groups{ch}.C;C.cloud_psd='gamma';
        assert(C.ns==8&&C.nz==60&&isequal(C.sel_map(1,:),[1 1 253.15 4 1 0 0 1 180 320 0]));
        if mode==2,C.sel_map(1,4)=1;end
        for i=1:5
            t=tasks{grp,i};ok=B.valid_mask_raw(t.fv,t.li,ch);valid(ch,i)=ok;if ~ok,continue;end
            x=nan(numel(C.frs),2);
            for j=1:numel(C.frs)
                [x(j,:),dt]=p3_rt_native(t,reshape(a.pin(i,:,:),60,5),double(a.ids(:,i)),C,j);
                seconds(mode)=seconds(mode)+dt;calls(mode)=calls(mode)+1;
            end
            hv(ch,i,:,mode)=reshape(mean(x,1),1,1,2);
            if mode==1
                e=abs(mean(x(:,C.pol_index))-B.TbMap_raw(t.fv,t.li,ch));max_control=max(max_control,e);
                assert(e<=1e-8,'P3:ExpandedControl','Saved whole-scene raw replay mismatch');
                if i<=3
                    e=max(abs(mean(x,1)-reshape(q.hv(ch,i,:,3),1,2)));max_fixture=max(max_fixture,e);
                    assert(e<=1e-8,'P3:ExpandedFixture','Frozen H/V replay mismatch');
                end
            end
        end
    end
    fprintf('SEG2_ID1_EXPANDED_RT mode=%d/2 control_K=%.12g fixture_K=%.12g calls=%d\n',mode,max_control,max_fixture,calls(mode));
end
low=[1:8 11:18];assert(isequaln(hv(low,:,:,1),hv(low,:,:,2)));
assert(isequal(all(isfinite(hv(:,:,:,1)),3),valid)&&isequal(all(isfinite(hv(:,:,:,2)),3),valid));
G=q.F.groups{23};C=G.C;C.cloud_psd='gamma';a=Q.group2;t=tasks{2,3};x=nan(numel(C.frs),2);
for j=1:numel(C.frs),x(j,:)=p3_rt_native(t,reshape(a.pin(3,:,:),60,5),double(a.ids(:,3)),C,j);end
reset=max(abs(mean(x,1)-reshape(hv(23,3,:,1),1,2)));assert(reset<=1e-8);
delta=nan(26,5);
for ch=1:26,delta(ch,:)=reshape(hv(ch,:,q.F.groups{ch}.C.pol_index,2)-hv(ch,:,q.F.groups{ch}.C.pol_index,1),1,5);end
mass=readtable(fullfile(pdir,'results','seg4_mass_path_priority_20261114_v1','layers.csv'));
mass=mass(mass.segment==2 & mass.habit_id==4,:);
opt=readtable(fullfile(pdir,'results','seg2_fixed_habit_optics_20261114_v1','layers.csv'));
newr=zeros(height(mass),1);
for i=1:height(mass)
    pick=opt.group==mass.group(i)&opt.fov==mass.fov(i)&opt.line==mass.line(i)&opt.level==mass.level(i)&opt.habit_id==1;
    r=opt.r(pick);assert(~isempty(r)&&max(r)-min(r)<=1e-12);newr(i)=r(1);
end
assert(height(mass)==39 && max(abs(newr-1))<max(abs(mass.r-1)));
assert(sum(abs(newr-1)>.2)<=sum(abs(mass.r-1)>.2));
report=struct('passed',true,'status','expanded_complete','identity',identity,'rt_calls',sum(calls)+2, ...
    'geometry_contexts',10,'imaging_columns',[Q.group1.fov(:) Q.group1.line(:)], ...
    'sounding_columns',[Q.group2.fov(:) Q.group2.line(:)],'control_max_K',max_control, ...
    'fixture_max_K',max_fixture,'atmosphere_max_error',max_input,'surface_max_error',max_surface, ...
    'low_HG_HV_bitwise_identical',true,'saved_seg4_ids_unchanged',true,'reset_K',reset, ...
    'cold_mass_layers',height(mass),'old_r_range',[min(mass.r) median(mass.r) max(mass.r)], ...
    'new_r_range',[min(newr) median(newr) max(newr)], ...
    'old_flagged',sum(abs(mass.r-1)>.2),'new_flagged',sum(abs(newr-1)>.2), ...
    'max_actual_channel_delta_K',max(abs(delta),[],'all','omitnan'), ...
    'delta_channel_K',delta,'seconds',seconds,'native_calls',calls, ...
    'default_changed',false,'h_evaluated',false, ...
    'limits','Saved five columns per geometry; no sample h or claim of full-scene accuracy; passed means engineering and mass diagnostic gates only');
assert(strcmp(p3_file_md5(kernel),identity.kernel_md5));
save('diagnostic.mat','hv','delta','valid','report','-v7.3');
fid=fopen('summary.json','w');assert(fid>=0);fileguard=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report));
if isfile('dotlrt_p3habit_diag.txt'),delete('dotlrt_p3habit_diag.txt');end
fprintf('SEG2_ID1_EXPANDED_PASS control_K=%.12g low_bitwise=1 reset_K=%.12g max_delta_K=%.12g flagged=%d_to_%d\n',max_control,reset,report.max_actual_channel_delta_K,report.old_flagged,report.new_flagged);
end
