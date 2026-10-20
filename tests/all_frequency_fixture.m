function F=all_frequency_fixture()
% Frozen same-input columns; worker-local persistent copy avoids repeated loads.
persistent saved
if ~isempty(saved),F=saved;return;end
pdir=fileparts(fileparts(mfilename('fullpath')));
P=load(fullfile(pdir,'data','p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat'),'P3');P=P.P3;
A=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');
O=load(fullfile(pdir,'data','obschain_cache_v1.mat'));O=O.C;
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
B=load(fullfile(pdir,'data','habit_lut_allfreq_v1.mat'));
M=load(fullfile(pdir,'data','habit_selection_map_L3.mat'));m=M.map;
Z=load(fullfile(pdir,'data','fastem_5.mat'));names=fieldnames(Z);f5=Z.(names{1});
sel=zeros(4,11);
sel(1,:)=[1 1 m.seg2_edges(1) m.seg2_habit(1) m.seg2_habit(2) 0 0 m.seg2_fallback m.seg2_valid 0];
sel(2,:)=[0 2 m.seg4_edges(1) m.seg4_habit(1) m.seg4_edges(2) m.seg4_habit(2) m.seg4_habit(3) m.seg4_fallback m.seg4_valid m.seg4_rho_rime_thr];
cols=[268 34;260 34;100 50;1 34];atmos=cell(1,4);pin=atmos;ids=atmos;
for k=1:4
    fv=cols(k,1);li=cols(k,2);ix=find(P.fv==fv&P.li==li,1);
    atmos{k}=squeeze(A.atmosphere_inputs(fv,li,:,:));
    pin{k}=squeeze(P.p3inA(ix,:,:));ids{k}=P.seg4ids(:,ix);
end
saved=struct('columns',cols,'atmosphere',{atmos},'p3in',{pin},'ids',{ids}, ...
    'ap',{A.atmos_param},'observation',O,'L4',L,'bank',B,'sel',sel,'f5',f5);
F=saved;
end
