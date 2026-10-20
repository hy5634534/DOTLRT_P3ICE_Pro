function report=test_selection_fast8()
% Approved bounded trial: unchanged physical rules, 8/2 um selection grids.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;cwd_guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
[~,tag]=fileparts(tempname);F=all_frequency_fixture();L=F.L4;
v=p3_selection_policy();f=p3_selection_policy('fast8');
assert(strcmp(v.profile,'validated')&&v.selection_dd_um==2&&v.refinement_dd_um==.5&&~v.trial);
assert(f.selection_dd_um==8&&f.refinement_dd_um==2&&f.trial&&f.sample_max_delta_TB_K==1);
rejected=false;try,p3_selection_policy('unknown');catch e,rejected=strcmp(e.identifier,'P3:SelectionProfile');end
assert(rejected);
P=struct('np',4,'fv',F.columns(:,1),'li',F.columns(:,2),'p3inA',zeros(4,60,5),'seg4ids',zeros(60,4));
for i=1:4,P.p3inA(i,:,:)=F.p3in{i};end
% Original optional-argument defaults must still match the preserved arithmetic.
blocks=cell(4,1);
for i=1:4
    a=p3_seg4_select_col_prep_reference(P.fv(i),P.li(i),F.p3in{i},L.habit_lut,L.meta,.5,.5,1e-6);
    b=p3_seg4_select_col_cached(P.fv(i),P.li(i),F.p3in{i},L.habit_lut,L.meta,.5,.5,1e-6);
    assert(isequaln(a,b));blocks{i}=make_rows(F.columns(i,:),b);
end
coarse=make_table(blocks);
[a,sa]=p3_refine_selection_prep_reference(P,coarse,L.habit_lut,L.meta,.5,.5,1e-6,false);
[b,sb]=p3_refine_selection_cached(P,coarse,L.habit_lut,L.meta,.5,.5,1e-6,false);
assert(isequaln(a,b)&&sa.checked==sb.checked&&sa.unstable==sb.unstable);
% Warm both geometry grids; compare three complete selection/refinement passes.
policies={v,f};seconds=zeros(3,2);outputs=cell(1,2);stats=outputs;
for k=1:2,select(P,L,policies{k});end
for rep=1:3
    for k=1:2
        t=tic;[outputs{k},stats{k}]=select(P,L,policies{k});seconds(rep,k)=toc(t);
    end
end
assert(isequaln(outputs{1},p3_finalize_selection(P,b)));
selection=struct('columns',F.columns,'seconds',seconds,'median_seconds',median(seconds,1), ...
    'speedup',median(seconds(:,1))/median(seconds(:,2)), ...
    'checked_layers',[stats{1}.checked stats{2}.checked], ...
    'unstable_fallbacks',[stats{1}.unstable stats{2}.unstable], ...
    'changed_final_layer_IDs',nnz(outputs{1}.seg4ids~=outputs{2}.seg4ids), ...
    'original_defaults_bitwise',true);
write_json(fullfile(pdir,'results',['fast8_selection_' tag '.json']),selection);
fprintf('FAST8_SELECTION_ASSERT defaults_bitwise=1 median_seconds=%.6f/%.6f speedup=%.3f changed_IDs=%d\n', ...
    selection.median_seconds,selection.speedup,selection.changed_final_layer_IDs);
% Same three real pixels and native backend for both profiles; no O-B tuning.
cfg=struct('flag_downsample',1,'fov_subset',[1 260 268],'line_subset',34, ...
    'MWRI_frequency_channel',1:26,'CHUNK',2,'flag_parallel',1,'num_workers',3, ...
    'flag_imaging',0,'flag_beam_convolve',0,'mode','continue','keep_worker_pool',true, ...
    'use_tb_cache',false,'run_label',['fast8_trial_' tag]);
pool_guard=onCleanup(@p3_release_worker_pool); %#ok<NASGU>
cfg.selection_profile='validated';base=p3_test_scene('auto',cfg);B=load(base.file);
cfg.selection_profile='fast8';candidate=p3_test_scene('auto',cfg);C=load(candidate.file);
assert(B.meta_out.nfail==0&&C.meta_out.nfail==0&&B.meta_out.nretry==0&&C.meta_out.nretry==0);
assert(B.meta_out.ncache_hits==0&&C.meta_out.ncache_hits==0);
assert(isequaln(B.valid_mask_raw,C.valid_mask_raw));
counts=arrayfun(@(ch)nnz(C.valid_mask_raw(:,:,ch)),1:26);assert(all(counts>=2));
d=abs(B.TbMap_raw(C.valid_mask_raw)-C.TbMap_raw(C.valid_mask_raw));
assert(all(isfinite(d)));channel_max=zeros(1,26);
for ch=1:26
    mask=C.valid_mask_raw(:,:,ch);x=abs(B.TbMap_raw(:,:,ch)-C.TbMap_raw(:,:,ch));channel_max(ch)=max(x(mask));
end
assert(all(channel_max([1:8 11:18])==0),'P3:Fast8HGChanged','HG outputs must stay identical');
assert(~strcmp(B.meta_out.run_identity,C.meta_out.run_identity));
QB=load(fullfile(pdir,'results',B.meta_out.freeze_file),'freeze');
QC=load(fullfile(pdir,'results',C.meta_out.freeze_file),'freeze');
for j=1:numel(QB.freeze.channels)
    assert(~strcmp(QB.freeze.channels(j).phash,QC.freeze.channels(j).phash));
end
assert(C.meta_out.run_config.selection_dd_um==8&&C.meta_out.run_config.selection_refinement_dd_um==2);
assert(C.meta_out.run_config.optical_dd_um==4&&C.meta_out.run_config.low_phase_matrix==0);
assert(isequal(B.meta_out.run_config.thresholds,C.meta_out.run_config.thresholds));
again=p3_test_scene('auto',cfg);R=load(again.file);
assert(R.meta_out.nrt==0&&R.meta_out.nreused==78&&isequaln(C.TbMap_raw,R.TbMap_raw));
report=struct('passed',max(d)<=1,'profile',f,'selection',selection,'scene_columns',[1 34;260 34;268 34], ...
    'channels',1:26,'valid_counts',counts,'sample_max_delta_TB_K',max(d), ...
    'median_p95_p99_delta_TB_K',prctile(d,[50 95 99]),'channel_max_delta_TB_K',channel_max, ...
    'same_backend',true,'HG_bitwise',true,'original_defaults_bitwise',true, ...
    'thresholds_and_refinement_trigger_unchanged',true,'optical_dd_um',4, ...
    'separate_run_and_prep_identity',true,'zero_RT_replay',true, ...
    'validated_scene',base.file,'fast8_scene',candidate.file, ...
    'workers',3,'default_profile_changed',false,'adopted_as_default',false, ...
    'full_scene_run',false,'full_scene_error_bound_established',false,'full_scene_h_verified',false);
file=fullfile(pdir,'results',['fast8_trial_' tag '.json']);
if max(d)>1
    write_json(file,report);
    error('P3:Fast8SampleLimit','max delta %.9g K > approved sample target 1 K; report %s',max(d),file);
end
% Explicit older MEX goes through the user's original all_channels script.
legacy=rmfield(cfg,'use_tb_cache');legacy.MWRI_frequency_channel=23;
legacy.mex_function='mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1';
old=p3_test_scene('all',legacy);O=load(old.file);
assert(O.meta_out.nfail==0&&O.meta_out.nretry==0);
mask=O.valid_mask_raw(:,:,23);x=abs(O.TbMap_raw(:,:,23)-C.TbMap_raw(:,:,23));
assert(max(x(mask))==0,'P3:Fast8LegacyMismatch','Both entry points must agree on CH23');
report.legacy_entry_CH23_delta_K=0;report.legacy_file=old.file;
write_json(file,report);
fprintf('FAST8_TRIAL_ASSERT_PASS max_delta_TB_K=%.9g <= 1 HG_delta=0 replay_RT=0 legacy_CH23_delta=0 report=%s\n',max(d),file);
end

function [out,stats]=select(P,L,policy)
blocks=cell(P.np,1);
for i=1:P.np
    b=p3_seg4_select_col_cached(P.fv(i),P.li(i),squeeze(P.p3inA(i,:,:)),L.habit_lut,L.meta,.5,.5,1e-6,policy.selection_dd_um*1e-6);
    blocks{i}=make_rows([P.fv(i) P.li(i)],b);
end
coarse=make_table(blocks);
[sel,stats]=p3_refine_selection_cached(P,coarse,L.habit_lut,L.meta,.5,.5,1e-6,false,policy.refinement_dd_um*1e-6);
out=p3_finalize_selection(P,sel);
end

function sr=make_rows(c,B)
sr=cell(height(B),13);
for k=1:height(B)
    sr(k,:)={c(1),c(2),B.level(k),B.Frime(k),B.rho_rime(k),B.choice_habit(k),B.choice_r_s4a(k), ...
        B.choice_cov_s4a(k),B.flag_fallback(k),B.min_M_rho_psd_s4a(k),B.M2_M_rho_psd_s4a(k),B.Mall_s4a_kgm3(k),B.dhi_m(k)};
end
end

function B=make_table(blocks)
names={'ch','fov','line','level','Frime','rho_rime','choice_habit','choice_r_s4a','choice_cov_s4a', ...
    'flag_fallback','min_M_rho_psd_s4a','M2_M_rho_psd_s4a','Mall_s4a_kgm3','dhi_m'};
B=cell2table(p3_collect_selection_rows(cell(0,14),blocks,23),'VariableNames',names);
end

function write_json(file,value)
assert(~isfile(file),'P3:OutputExists','Refuse to overwrite %s',file);
fid=fopen(file,'w');assert(fid>=0);guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(value));
end
