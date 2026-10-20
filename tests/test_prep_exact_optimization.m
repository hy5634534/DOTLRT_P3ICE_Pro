function report=test_prep_exact_optimization()
% Bounded regression: 3 real columns, all grids/outputs, unchanged refinement,
% row order, and actual CH23 preprocessing/RT/replay. No whole-scene run.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;cwd_guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
F=all_frequency_fixture();ix=[1 2 4];L=F.L4;
cols=F.columns(ix,:);oldrows=cell(3,1);newrows=oldrows;layer_cases=0;times=zeros(3,2);
P=struct('np',3,'fv',cols(:,1),'li',cols(:,2),'p3inA',zeros(3,60,5),'seg4ids',zeros(60,3));
for i=1:3
    pin=F.p3in{ix(i)};P.p3inA(i,:,:)=pin;
    for dd=[.5 1 2 4 8]*1e-6
        for lv=find(pin(:,3)>0)'
            args={pin(lv,4),pin(lv,5),pin(lv,1),pin(lv,2),pin(lv,3),L.habit_lut,L.meta,.5,.5,1e-6,dd};
            a=cell(1,10);b=a;[a{:}]=p3_seg4_select_layer_prep_reference(args{:});
            [b{:}]=p3_seg4_select_layer_cached(args{:});
            assert(isequaln(a,b),'P3:PrepLayerChanged','Ten layer outputs differ');layer_cases=layer_cases+1;
        end
    end
    t=tic;A=p3_seg4_select_col_prep_reference(cols(i,1),cols(i,2),pin,L.habit_lut,L.meta,.5,.5,1e-6);times(i,1)=toc(t);
    t=tic;B=p3_seg4_select_col_cached(cols(i,1),cols(i,2),pin,L.habit_lut,L.meta,.5,.5,1e-6);times(i,2)=toc(t);
    assert(isequaln(A,B));oldrows{i}=rows(cols(i,:),A);newrows{i}=rows(cols(i,:),B);
end
% Exercise exact equality at PSD/riming boundaries and on cache invalidation.
for fr=[0 .5 1]
    for mu=[0 2]
        args={fr,300,mu,1000,1e6,L.habit_lut,L.meta,.5,.5,1e-6,2e-6};
        a=cell(1,10);b=a;[a{:}]=p3_seg4_select_layer_prep_reference(args{:});[b{:}]=p3_seg4_select_layer_cached(args{:});
        assert(isequaln(a,b));layer_cases=layer_cases+1;
    end
end
for variant=1:2
    h=L.habit_lut;m=L.meta;
    if variant==1,h(:,2,1)=h(:,2,1)*1.001;else,m.nbin(1)=m.nbin(1)-1;end
    pin=F.p3in{1};lv=find(pin(:,3)>0,1);args={pin(lv,4),pin(lv,5),pin(lv,1),pin(lv,2),pin(lv,3),h,m,.5,.5,1e-6,.5e-6};
    a=cell(1,10);b=a;[a{:}]=p3_seg4_select_layer_prep_reference(args{:});[b{:}]=p3_seg4_select_layer_cached(args{:});assert(isequaln(a,b));
    layer_cases=layer_cases+1;
end
prefix=[num2cell(9*ones(size(oldrows{1},1),1)) oldrows{1}];
expected=collect_old(prefix,oldrows,23);actual=p3_collect_selection_rows(prefix,newrows,23);
assert(isequaln(expected,actual));
assert(isequaln(prefix,p3_collect_selection_rows(prefix,{cell(0,13)},23)));
assert(isequaln(cell(0,14),p3_collect_selection_rows(cell(0,14),{},23)));
names={'ch','fov','line','level','Frime','rho_rime','choice_habit','choice_r_s4a','choice_cov_s4a', ...
    'flag_fallback','min_M_rho_psd_s4a','M2_M_rho_psd_s4a','Mall_s4a_kgm3','dhi_m'};
coarse=cell2table(actual([actual{:,1}]==23,:),'VariableNames',names);
[A,sa]=p3_refine_selection_prep_reference(P,coarse,L.habit_lut,L.meta,.5,.5,1e-6,false);
[B,sb]=p3_refine_selection_cached(P,coarse,L.habit_lut,L.meta,.5,.5,1e-6,false);
assert(isequaln(A,B)&&sa.checked==sb.checked&&sa.unstable==sb.unstable);
oldP=p3_finalize_selection(P,A);newP=p3_finalize_selection(P,B);assert(isequaln(oldP,newP));
% Same synthetic metadata workload as the diagnostic; compare contents too.
template=oldrows{1}(1:5,:);blocks=repmat({template},3000,1);
prefix=repmat([num2cell(9*ones(5,1)) template],2000,1);
t=tic;slow=collect_old(prefix,blocks,23);join_old=toc(t);
t=tic;fast=p3_collect_selection_rows(prefix,blocks,23);join_fast=toc(t);assert(isequaln(slow,fast));
fprintf('PREP_EXACT_ASSERT layers=%d ten_outputs_bitwise=1 IDs_bitwise=1 join_seconds=%.6f/%.6f\n',layer_cases,join_old,join_fast);
% Run the direct-entry user's implementation on exactly 3 S2 pixels.
[~,tag]=fileparts(tempname);
cfg=struct('flag_downsample',1,'fov_subset',cols(:,1)','line_subset',34,'MWRI_frequency_channel',23, ...
    'CHUNK',2,'flag_parallel',0,'num_workers',1,'flag_imaging',0,'flag_beam_convolve',0, ...
    'mode','continue','high_reference_online',true,'mex_function','mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1', ...
    'run_label',['prep_exact_' tag]);
scene=p3_test_scene('all',cfg);S=load(scene.file);assert(S.meta_out.nfail==0&&nnz(S.valid_mask(:,:,23))==3);
delta=0;
for i=1:3
    frs=[164.75 166.25];tb=zeros(1,2);
    for k=1:2
        sf=zeros(9,3);fv=cols(i,1);li=cols(i,2);
        for j=1:9
            ang=(j-1)*10;[~,refl]=calcemis(frs(k),ang,0,1,[F.ap{14}(fv,li) F.f5], ...
                [F.ap{12}(fv,li) F.ap{13}(fv,li)],F.ap{19}(fv,li));sf(j,:)=[ang refl(1) refl(2)];
        end
        out=cell(1,8);
        [out{:}]=mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1(407,F.observation.obs.Zen(fv,li),1,[frs(k) 0 0 200 .05], ...
            8,9,sf,60,F.atmosphere{ix(i)},0,1,squeeze(oldP.p3inA(i,:,:)),1,L.habit_lut,L.gcorr_lut, ...
            [1 0 0 1],F.sel,oldP.seg4ids(:,i));tb(k)=out{1}(2);
    end
    d=abs(S.TbMap_raw(cols(i,1),34,23)-mean(tb));assert(d==0);delta=max(delta,d);
end
replay=p3_test_scene('all',cfg);T=load(replay.file);assert(T.meta_out.nrt==0&&T.meta_out.nreused==3&&isequaln(S.TbMap_raw,T.TbMap_raw));
report=struct('passed',true,'columns',cols,'layer_cases',layer_cases,'all_ten_layer_outputs_bitwise',true, ...
    'final_selection_and_ids_bitwise',true,'refined_layers',sb.checked,'unstable_fallbacks',sb.unstable, ...
    'row_order_and_contents_bitwise',true,'column_seconds_reference_candidate',times, ...
    'join_test',struct('prefix_rows',10000,'blocks',3000,'reference_seconds',join_old,'candidate_seconds',join_fast), ...
    'real_scene_max_delta_TB_K',delta,'replay_RT_calls',0,'scene_file',scene.file, ...
    'PSD_changed',false,'integration_grid_changed',false,'thresholds_changed',false,'full_scene_run',false);
file=fullfile(pdir,'results',['prep_exact_optimization_' tag '.json']);assert(~isfile(file));
fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('PREP_OPTIMIZATION_ASSERT_PASS max_delta_TB_K=0 replay_RT=0 report=%s\n',file);
end
function sr=rows(c,B)
sr=cell(height(B),13);
for k=1:height(B)
    sr(k,:)={c(1),c(2),B.level(k),B.Frime(k),B.rho_rime(k),B.choice_habit(k),B.choice_r_s4a(k), ...
        B.choice_cov_s4a(k),B.flag_fallback(k),B.min_M_rho_psd_s4a(k),B.M2_M_rho_psd_s4a(k),B.Mall_s4a_kgm3(k),B.dhi_m(k)};
end
end
function result=collect_old(result,blocks,ch)
for i=1:numel(blocks)
    if ~isempty(blocks{i}),result=[result;num2cell(ch*ones(size(blocks{i},1),1)) blocks{i}];end %#ok<AGROW>
end
end
