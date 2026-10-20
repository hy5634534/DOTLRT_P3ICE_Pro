function run_baseline_check()
% run_baseline_check  整合项目启动自检 (只读, 1 像元 x 1 通道 = 2 RT):
%   1) 关键文件/目录存在性与 mex/LUT hash 断言 (与 README 冻结版本一致);
%   2) 165.5V 中心 (268,34) 用冻结 L3 mex + 整合版数据复现基线 154.899716818476 (±0.01),
%      验证 functions/ + data/abcd_inputs.mat + data/fastem_5.mat + mex/LUT 整合链路可运行;
%   3) 同一像元 MPH 模式 (seg4_id=0 全 S3 回退) 与 L3 两边带 TB 逐位一致 (快速模式回归)。
%   不写项目结果目录 (diag 落在 cwd=临时目录)。
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'tests'),fullfile(pdir,'functions'), fullfile(pdir,'mex'), fullfile(pdir,'functions','vendor'), '-begin');
scr=tempname(fullfile(pdir,'scratch')); if ~exist(scr,'dir'), mkdir(scr); end
cd(scr);
% ---- 1. 存在性/hash 断言 ----
[~,h1]=system(sprintf('md5sum %s', fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH.mexa64'))); h1=strtrim(h1(1:32));
[~,h2]=system(sprintf('md5sum %s', fullfile(pdir,'data','habit_lut_L4.mat'))); h2=strtrim(h2(1:32));
[~,h3]=system(sprintf('md5sum %s', fullfile(pdir,'data','habit_lut_p2.mat'))); h3=strtrim(h3(1:32));
[~,h4]=system(sprintf('md5sum %s', fullfile(pdir,'data','p3_seg4_freeze_v2.mat'))); h4=strtrim(h4(1:32));
assert(strcmp(h1,'f4800b243020d82d62de8a5ed6f9892b'), 'MPH mex hash 不符: %s', h1);
assert(strcmp(h2,'fd774eeada333714ac32a8bdc137c43a'), 'L4 LUT hash 不符: %s', h2);
assert(strcmp(h3,'70d0236805d6a83d94fd881a9f6c93a3'), 'p2 LUT hash 不符: %s', h3);
assert(strcmp(h4,'60116476458e773b7b0faab123417a3f'), 'v2 冻结 hash 不符: %s', h4);
need={p3_test_scene('archive_file','DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH.m'), fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_L3.mexa64'), ...
    fullfile(pdir,'functions','vendor','WRFdata_quality_control.m'), ...
    fullfile(pdir,'data','abcd_inputs.mat'), fullfile(pdir,'data','fastem_5.mat'), ...
    fullfile(pdir,'data','obschain_cache_v1.mat'), fullfile(pdir,'data','habit_selection_map_L3.mat'), ...
    fullfile(pdir,'data','wrf_txt','modelTemperature2024-01-13_18:30:00.txt'), ...
    fullfile(pdir,'data','wrf_txt','modelRHumidity2024-01-13_18:30:00.txt')};
for k=1:numel(need), assert(any(exist(need{k},'file')==[2 3]), '缺失: %s', need{k}); end  % exist: 2=文件 3=mex
fprintf('[1] 关键文件与 hash 断言通过 (MPH mex %s, L4 LUT %s, v2 %s)\n', h1(1:8), h2(1:8), h4(1:8));
% ---- 2. 165.5V 中心 L3 基线复现 (2 RT) ----
S=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');
atmi=S.atmosphere_inputs; apS=S.atmos_param;
AB=load(fullfile(pdir,'data','p3_psd_branch_audit.mat')); tab=AB.tab;
F5=load(fullfile(pdir,'data','fastem_5.mat')); fff=fieldnames(F5); f5=F5.(fff{1});
P2=load(fullfile(pdir,'data','habit_lut_p2.mat'));
MP=load(fullfile(pdir,'data','habit_selection_map_L3.mat')); map=MP.map;
CC=load(fullfile(pdir,'data','obschain_cache_v1.mat')); C=CC.C;
sel_map=zeros(4,11);
sel_map(1,:)=[1,1,map.seg2_edges(1),map.seg2_habit(1),map.seg2_habit(2),0,0,map.seg2_fallback,map.seg2_valid(1),map.seg2_valid(2),0];
sel_map(2,:)=[0,2,map.seg4_edges(1),map.seg4_habit(1),map.seg4_edges(2),map.seg4_habit(2),map.seg4_habit(3),map.seg4_fallback,map.seg4_valid(1),map.seg4_valid(2),map.seg4_rho_rime_thr];
sel_map(3,:)=[2,2,map.ensemble_seg2(1),map.ensemble_seg2(2),0,0,map.ensemble_seg2_habit(1),map.ensemble_seg2_habit(2),0,0,0];
sel_map(4,:)=[2,2,map.ensemble_seg4(1),map.ensemble_seg4(2),0,0,map.ensemble_seg4_habit(1),map.ensemble_seg4_habit(2),0,0,0];
fv=268; li=34;
T_59=squeeze(atmi(fv,li,2:60,3)); p_59=squeeze(atmi(fv,li,2:60,2))*100;
q_59=bm60(apS{7}(fv,li,:)); N_59=bm60(apS{9}(fv,li,:));
qr_59=bm60(apS{10}(fv,li,:)); br_59=bm60(apS{22}(fv,li,:));
qv_59=bm60(apS{5}(fv,li,:));
Rr=P3_PSD_reconstruct(q_59,N_59,qr_59,br_59,T_59,p_59,qv_59, ...
    zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab,struct(),NaN(59,1));
p3in=zeros(60,5); kk=find(Rr.ok);
p3in(kk+1,1)=Rr.mu(kk); p3in(kk+1,2)=Rr.lam(kk); p3in(kk+1,3)=Rr.n0_mass(kk).*Rr.rho_dry(kk);
p3in(kk+1,4)=Rr.Frime(kk); p3in(kk+1,5)=Rr.rho_rime(kk);
frs=[164.75 166.25]; ang=0:10:80;
tb3=zeros(2,1); tbm=zeros(2,1);
for jj=1:2
    sf=zeros(9,3);
    for ai=1:9
        [~,refl]=calcemis(frs(jj),ang(ai),0,1,[apS{14}(fv,li) f5],[apS{12}(fv,li) apS{13}(fv,li)],apS{19}(fv,li));
        sf(ai,:)=[ang(ai) refl(1) refl(2)];
    end
    o=cell(1,8);
    [o{1:8}]=mex_matlab_mrt_P3ICE_L3(407,C.obs.Zen(fv,li),1,[frs(jj) 0 0 200 0.05],8,9,sf,60,squeeze(atmi(fv,li,:,:)),0,1,p3in,1,P2.habit_lut,P2.gcorr_lut,[1 0 0 0],sel_map);
    tb3(jj)=o{1}(2);
    L4=load(fullfile(pdir,'data','habit_lut_L4.mat'));
    [o{1:8}]=mex_matlab_mrt_P3ICE_MPH(407,C.obs.Zen(fv,li),1,[frs(jj) 0 0 200 0.05],8,9,sf,60,squeeze(atmi(fv,li,:,:)),0,1,p3in,1,L4.habit_lut,L4.gcorr_lut,[1 0 0 1],sel_map,zeros(60,1));
    tbm(jj)=o{1}(2);
end
assert(abs(mean(tb3)-154.899716818476)<=0.01, 'L3 基线复现失败: %.9f', mean(tb3));
assert(all(tbm==tb3), 'MPH(全S3回退) 与 L3 不逐位一致: %s vs %s', mat2str(tbm,9), mat2str(tb3,9));
fprintf('[2] 165.5V 中心 L3 基线复现通过: %.9f (基线 154.899716818476) | MPH 全回退逐位一致\n', mean(tb3));
fprintf('=== 整合项目自检全部通过 (2 RT; 未写项目目录) ===\n');
end

function y=bm60(x59)
y=zeros(59,1); y(1)=x59(1);
for l=2:59, y(l)=0.5*(x59(l-1)+x59(l)); end
end
