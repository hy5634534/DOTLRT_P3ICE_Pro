function report=test_approved_dd4()
% New cached 4 um binary must reproduce the user's reviewed 4 um experiment.
% This is TB equivalence to that experiment, NOT equivalence to 2 um V4.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
name='mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1';
baselinefile=fullfile(pdir,'scratch','tp29d6842a_fbfb_4be6_89cf_8bd55cef5e09','dd4_impact_partial.mat');
Q=load(baselinefile,'records');reference=Q.records;assert(numel(reference)==54);
if ~isfile(fullfile(pdir,'mex',[name '.' mexext]))
    build_p3_fast_mex(name,'hydrometeor_P3_psd_gridcache_dd4.f90');
end
P=load(fullfile(pdir,'data','p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat'),'P3');P=P.P3;
A=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');ap=A.atmos_param;
O=load(fullfile(pdir,'data','obschain_cache_v1.mat'));O=O.C;
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
M=load(fullfile(pdir,'data','habit_selection_map_L3.mat'));m=M.map;
F=load(fullfile(pdir,'data','fastem_5.mat'));names=fieldnames(F);f5=F.(names{1});
sel=zeros(4,11);
sel(1,:)=[1 1 m.seg2_edges(1) m.seg2_habit(1) m.seg2_habit(2) 0 0 m.seg2_fallback m.seg2_valid 0];
sel(2,:)=[0 2 m.seg4_edges(1) m.seg4_habit(1) m.seg4_edges(2) m.seg4_habit(2) m.seg4_habit(3) m.seg4_fallback m.seg4_valid m.seg4_rho_rime_thr];
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);
fn=str2func(name);records={};
for i=1:numel(reference)
    rec=reference(i);fv=rec.column(1);li=rec.column(2);pixel=find(P.fv==fv&P.li==li,1);
    sf=zeros(9,3);
    for k=1:9
        ang=(k-1)*10;[~,r]=calcemis(rec.freq,ang,0,1,[ap{14}(fv,li) f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
        sf(k,:)=[ang r(1) r(2)];
    end
    hf=1;flags=[1 0 0 1];
    if strcmp(rec.mode,'S1'),hf=0;flags=zeros(1,4);elseif strcmp(rec.mode,'S3'),flags=[1 0 0 0];end
    out=cell(1,8);t=tic;
    [out{:}]=fn(407,O.obs.Zen(fv,li),1,[rec.freq 0 0 200 .05],8,9,sf,60, ...
        squeeze(A.atmosphere_inputs(fv,li,:,:)),0,1,squeeze(P.p3inA(pixel,:,:)),hf, ...
        L.habit_lut,L.gcorr_lut,flags,sel,P.seg4ids(:,pixel));
    elapsed=toc(t);same=isequaln(out{1},rec.TB_HV_experiment);
    records{end+1}=struct('column',rec.column,'freq',rec.freq,'mode',rec.mode, ...
        'TB_HV_candidate',out{1},'TB_HV_approved_experiment',rec.TB_HV_experiment, ...
        'TB_HV_V4',rec.TB_HV_reference,'bitwise_to_experiment',same, ...
        'delta_to_experiment_K',out{1}-rec.TB_HV_experiment, ...
        'delta_to_V4_K',out{1}-rec.TB_HV_reference,'candidate_seconds',elapsed, ...
        'V4_seconds',rec.reference_seconds,'experiment_seconds',rec.experiment_seconds, ...
        'cold_table',rec.cold_table,'outputs',{out}); %#ok<AGROW>
    save(fullfile(work,'approved_dd4_partial.mat'),'records');
    fprintf('APPROVED_DD4 %d/54 %g %s exact_to_dd4=%d seconds=%.3f\n',i,rec.freq,rec.mode,same,elapsed);
    assert(same&&all(isfinite(out{1}(:))),'P3:DD4Changed','Cached 4 um differs from reviewed experiment');
end
report=struct('passed',true,'candidate',name,'candidate_md5',p3_file_md5(fullfile(pdir,'mex',[name '.' mexext])), ...
    'comparison','H/V brightness temperatures bitwise to reviewed 4 um experiment; not to V4', ...
    'n_cases',numel(records),'TB_HV_bitwise_to_experiment',true,'max_abs_delta_to_experiment_K',0, ...
    'optical_dd_um',4,'selection_dd_um',2,'selection_refinement_dd_um',.5, ...
    'experiment_md5','5a60468ec69b90ade2e82bb3774f19a9','records',[records{:}], ...
    'baseline_file',baselinefile,'baseline_md5',p3_file_md5(baselinefile), ...
    'impact_report_md5',p3_file_md5(fullfile(pdir,'results','optical_dd4_impact_20261017.mat')), ...
    'approval_md5',p3_file_md5(fullfile(pdir,'logs','dd4_user_approval_20261017.json')), ...
    'work',work,'all_eight_outputs_tested',false,'production_remains_paused',true);
report.file=fullfile(pdir,'results',['approved_dd4_' name '.mat']);
assert(~isfile(report.file),'P3:ExistingReport','Preserve previous report');save(report.file,'report');
fid=fopen([report.file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('APPROVED_DD4_NATIVE_PASS %s\n',report.file);
% Stay in this MATLAB process to retain native frequency tables for integration.
test_approved_dd4_scene();
end
