function freeze_softmie_lut_ref()
% freeze_softmie_lut_ref  软球 Mie LUT 化回归的参考基线冻结 (步骤1)。
%   用冻结 mex (f4800b24) 跑一组代表柱 x 覆盖频率, 存 TB 与逐层逐段光学(diag), 并 md5。
%   代表柱: S2 网格 (abcd 原生, 无 WRF 依赖) 覆盖 强冰/中冰/弱冰/无冰; 频率 89/164.75/166.25/176.31。
%   验收容差(写死): max|ΔTB|<=0.10 K, median|ΔTB|<=0.01 K (逐通道), valid/两边带/无NaN一致。
%   只读资产; 输出 results/p3_softmie_lut_ref.mat + .md5。
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'), fullfile(pdir,'mex'), fullfile(pdir,'functions','vendor'), '-begin');
scr=tempname(fullfile(pdir,'scratch')); if ~exist(scr,'dir'), mkdir(scr); end
S=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');
atmi=S.atmosphere_inputs; apS=S.atmos_param;
AB=load(fullfile(pdir,'data','p3_psd_branch_audit.mat')); tab=AB.tab;
F5=load(fullfile(pdir,'data','fastem_5.mat')); fff=fieldnames(F5); f5=F5.(fff{1});
L4=load(fullfile(pdir,'data','habit_lut_L4.mat')); HL=L4.habit_lut; meta=L4.meta;
LUT9=L4.habit_lut; GC9=L4.gcorr_lut;
MP=load(fullfile(pdir,'data','habit_selection_map_L3.mat')); map=MP.map;
CC=load(fullfile(pdir,'data','obschain_cache_v1.mat')); C=CC.C;
sel_map=zeros(4,11);
sel_map(1,:)=[1,1,map.seg2_edges(1),map.seg2_habit(1),map.seg2_habit(2),0,0,map.seg2_fallback,map.seg2_valid(1),map.seg2_valid(2),0];
sel_map(2,:)=[0,2,map.seg4_edges(1),map.seg4_habit(1),map.seg4_edges(2),map.seg4_habit(2),map.seg4_habit(3),map.seg4_fallback,map.seg4_valid(1),map.seg4_valid(2),map.seg4_rho_rime_thr];
sel_map(3,:)=[2,2,map.ensemble_seg2(1),map.ensemble_seg2(2),0,0,map.ensemble_seg2_habit(1),map.ensemble_seg2_habit(2),0,0,0];
sel_map(4,:)=[2,2,map.ensemble_seg4(1),map.ensemble_seg4(2),0,0,map.ensemble_seg4_habit(1),map.ensemble_seg4_habit(2),0,0,0];
THR_COV=0.5; THR_MPSD=0.5; TIE_REL=1e-6;
[~,h1]=system(sprintf('md5sum %s', fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH.mexa64'))); h1=strtrim(h1(1:32));
assert(strcmp(h1,'f4800b243020d82d62de8a5ed6f9892b'), '参考 mex 不是 f4800b24: %s', h1);
% 代表柱 (S2 网格 fov,line)
cols=[268 34; 260 34; 272 36; 265 32; 275 34; 262 38; ...   % 强冰(雪带)
      247 34; 230 34; 220 36; 250 36; ...                   % 中/弱冰
      1 34; 40 34; 100 50; 150 34; 200 50; 300 50; 350 34; 400 50; 450 34; 490 50]; % 无冰/晴空
freqs=[89 164.75 166.25 176.31];
nc=size(cols,1); nf=numel(freqs);
TB=nan(nc,nf); diag=cell(nc,nf);
for i=1:nc
  fv=cols(i,1); li=cols(i,2);
  T_59=squeeze(atmi(fv,li,2:60,3)); p_59=squeeze(atmi(fv,li,2:60,2))*100;
  q_59=bm60(apS{7}(fv,li,:)); N_59=bm60(apS{9}(fv,li,:));
  qr_59=bm60(apS{10}(fv,li,:)); br_59=bm60(apS{22}(fv,li,:)); qv_59=bm60(apS{5}(fv,li,:));
  Rr=P3_PSD_reconstruct(q_59,N_59,qr_59,br_59,T_59,p_59,qv_59, ...
      zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab,struct(),NaN(59,1));
  p3in=zeros(60,5); kk=find(Rr.ok);
  p3in(kk+1,1)=Rr.mu(kk); p3in(kk+1,2)=Rr.lam(kk); p3in(kk+1,3)=Rr.n0_mass(kk).*Rr.rho_dry(kk);
  p3in(kk+1,4)=Rr.Frime(kk); p3in(kk+1,5)=Rr.rho_rime(kk);
  B=p3_seg4_select_col(fv,li,p3in,HL,meta,THR_COV,THR_MPSD,TIE_REL);
  seg4id=zeros(60,1);
  for r=1:height(B)
    if B.flag_fallback(r)==0 && ~isnan(B.choice_habit(r)), seg4id(B.level(r)+1)=B.choice_habit(r); end
  end
  atm=squeeze(atmi(fv,li,:,:)); zen=C.obs.Zen(fv,li);
  for jj=1:nf
    fr=freqs(jj); sf=zeros(9,3); ang=0:10:80;
    for ai=1:9
      [~,refl]=calcemis(fr,ang(ai),0,1,[apS{14}(fv,li) f5],[apS{12}(fv,li) apS{13}(fv,li)],apS{19}(fv,li));
      sf(ai,:)=[ang(ai) refl(1) refl(2)];
    end
    cd(scr);
    o=cell(1,8);
    [o{1:8}]=mex_matlab_mrt_P3ICE_MPH(407,zen,1,[fr 0 0 200 0.05],8,9,sf,60,atm,0,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,seg4id);
    TB(i,jj)=o{1}(2);
    [nm,dat]=parsehabit('dotlrt_p3habit_diag.txt');
    diag{i,jj}=struct('names',{nm},'dat',dat);
  end
  fprintf('参考柱 (%d,%d) 完成: 89V %.2f | 165.5V %.2f | 176.31V %.2f\n', fv, li, TB(i,1), mean(TB(i,2:3)), TB(i,4));
end
ref=struct('cols',cols,'freqs',freqs,'TB',TB,'diag',{diag}, ...
  'tols',struct('maxTB',0.10,'medTB',0.01), ...
  'mex_md5',h1,'LUT_md5','fd774eeada333714ac32a8bdc137c43a', ...
  'v2_md5','60116476458e773b7b0faab123417a3f', ...
  'date',datestr(now,'yyyy-mm-dd HH:MM:SS'), ...
  'note','软球 Mie LUT 化回归参考 (f4800b24, 在线 bhmie); 18 柱 x 4 频');
save(fullfile(pdir,'results','p3_softmie_lut_ref.mat'),'ref','-v7.3');
system(sprintf('md5sum %s > %s', fullfile(pdir,'results','p3_softmie_lut_ref.mat'), ...
  fullfile(pdir,'results','p3_softmie_lut_ref.md5')));
fprintf('[冻结] results/p3_softmie_lut_ref.mat + .md5 (%d 柱 x %d 频)\n', nc, nf);
end

function [names,dat]=parsehabit(f)
fid=fopen(f);
hdr=fgetl(fid);
names=strsplit(strtrim(strrep(hdr,'#','')));
i0=find(strcmp(names,'level'),1); names=names(i0:end);
dat=zeros(0,numel(names));
while true
  L=fgetl(fid);
  if ~ischar(L), break; end
  toks=regexp(strtrim(L),'\s+','split');
  v=zeros(1,numel(toks));
  for kk=1:numel(toks)
    t=toks{kk};
    mm=regexp(t,'^(-?\d+\.\d+)([-+]\d+)$','tokens');
    if ~isempty(mm), t=[mm{1}{1} 'E' mm{1}{2}]; end
    v(kk)=str2double(t);
  end
  if numel(v)~=numel(names), continue; end
  dat(end+1,:)=v; %#ok<AGROW>
end
fclose(fid);
end

function y=bm60(x59)
y=zeros(59,1); y(1)=x59(1); for l=2:59, y(l)=0.5*(x59(l-1)+x59(l)); end
end
