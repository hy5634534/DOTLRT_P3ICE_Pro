function report=test_optics_dd4_impact(baselinefile)
% EXPERIMENT ONLY. Fixed PSD/selection; change optical quadrature 2 -> 4 um.
% Compare channel-combined simulated TB to V4 on the exact native regression columns.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
name='mex_matlab_mrt_P3ICE_MPH_DD4_EXPERIMENT';
if nargin<1,baselinefile=fullfile(pdir,'results','native_shared_mex_matlab_mrt_P3ICE_MPH_FAST_V1.mat');end
Q=load(baselinefile,'report');reference=Q.report;assert(reference.passed&&reference.max_abs_delta_K==0);
if ~isfile(fullfile(pdir,'mex',[name '.' mexext]))
    build_p3_fast_mex(name,'hydrometeor_P3_psd_dd4_experiment.f90');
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
fn=str2func(name);records=reference.records;
for i=1:numel(records)
    rec=records(i);fv=rec.column(1);li=rec.column(2);pixel=find(P.fv==fv&P.li==li,1);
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
    records(i).experiment_seconds=toc(t);records(i).TB_HV_experiment=out{1};
    records(i).experiment_delta_K=out{1}-rec.TB_HV_reference;
    assert(all(isfinite(out{1}(:))));
    save(fullfile(work,'dd4_impact_partial.mat'),'records');
    fprintf('DD4_IMPACT %d/%d %g %s dTB_HV_K=%s\n',i,numel(records),rec.freq,rec.mode,mat2str(records(i).experiment_delta_K,10));
end
report=finalize_optics_dd4_impact(work,baselinefile,name);
end
