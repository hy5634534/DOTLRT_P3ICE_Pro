function report=regress_softmie_lut(mex_name)
% regress_softmie_lut  软球 Mie LUT 回归 (步骤5): LUT mex 跑参考基线的同批柱 x 频率,
%   对比 TB (max/median|ΔTB|, 使用冻结 ref.tols，不放宽容差) 与逐层逐段光学(diag), 并计时。
%   只读资产; 输出唯一 results/softmie_regress_<mex>_<tag>.mat + 控制台报告。
if nargin<1,mex_name='mex_matlab_mrt_P3ICE_MPH_LUT_V4';end
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'), fullfile(pdir,'mex'), fullfile(pdir,'functions','vendor'), '-begin');
scr=tempname;mkdir(scr);oldcwd=pwd;guard=onCleanup(@()cd(oldcwd));
R=load(fullfile(pdir,'results','p3_softmie_lut_ref.mat')); ref=R.ref;
assert(strcmp(p3_file_md5(fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH.mexa64')),ref.mex_md5));
mex_fn=str2func(mex_name);seg2_equal=true;optical_nonnegative=true;seg2_fallback_rows=0;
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
cols=ref.cols; freqs=ref.freqs; nc=size(cols,1); nf=numel(freqs);
TB=nan(nc,nf); tRT=nan(nc,nf); diag=cell(nc,nf);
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
    t0=tic;
    [o{1:8}]=mex_fn(407,zen,1,[fr 0 0 200 0.05],8,9,sf,60,atm,0,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,seg4id);
    tRT(i,jj)=toc(t0);
    TB(i,jj)=o{1}(2);
    [nm,dat]=parsehabit('dotlrt_p3habit_diag.txt');
    diag{i,jj}=struct('names',{nm},'dat',dat);
    d0=ref.diag{i,jj}.dat; n0=ref.diag{i,jj}.names;
    segidx=find(strcmp(nm,'seg'),1);segidx0=find(strcmp(n0,'seg'),1);
    fbidx=find(strcmp(nm,'fb_mfrac'),1);fbidx0=find(strcmp(n0,'fb_mfrac'),1);
    % Only pure-habit seg2 is isolated from a soft-Mie replacement. Seg2 bins
    % outside habit coverage legitimately use the same soft-Mie backend.
    pure=dat(:,segidx)==2 & dat(:,fbidx)==0 & d0(:,fbidx0)==0;
    seg2_equal=seg2_equal && isequaln(dat(pure,:),d0(pure,:));
    seg2_fallback_rows=seg2_fallback_rows+nnz(dat(:,segidx)==2 & dat(:,fbidx)>0);
    ki=[find(strcmp(nm,'Kab'),1),find(strcmp(nm,'Ksca'),1)];
    optical_nonnegative=optical_nonnegative && all(reshape(dat(:,ki)>=-1e-12,[],1));
  end
  fprintf('LUT 柱 (%d,%d) 完成: 89V %.4f | 165.5V %.4f | 176.31V %.4f\n', fv, li, TB(i,1), mean(TB(i,2:3)), TB(i,4));
end
dTB=TB-ref.TB;
assert(all(isfinite(TB(:))), 'LUT 结果含非有限值');
fprintf('\n=== LUT vs 参考 (f4800b24) TB 差异 ===\n');
for jj=1:nf
  fprintf('freq %6.2f GHz: max|dTB| = %.4f K | median|dTB| = %.4f K | p99 = %.4f K (n=%d)\n', ...
    freqs(jj), max(abs(dTB(:,jj))), median(abs(dTB(:,jj))), prctile(abs(dTB(:,jj)),99), nc);

end
% ---- 光学逐段对比 (强冰柱 89 GHz, seg 汇总) ----
i1=find(cols(:,1)==268 & cols(:,2)==34); jj1=find(freqs==89);
if ~isempty(i1) && ~isempty(jj1)
  d1=diag{i1,jj1}.dat; n1=diag{i1,jj1}.names;
  d0=ref.diag{i1,jj1}.dat; n0=ref.diag{i1,jj1}.names;
  gi=@(n)find(strcmp(n,'seg'),1); gk=@(n)find(strcmp(n,'Ksca'),1);
  fprintf('强冰柱 89GHz: Ksca 逐层逐段相对差 max %.3g / 中位 %.3g (参考在线 bhmie)\n', ...
    max(abs(d1(:,gk(n1))-d0(:,gk(n0)))./max(abs(d0(:,gk(n0))),1e-30)), ...
    median(abs(d1(:,gk(n1))-d0(:,gk(n0)))./max(abs(d0(:,gk(n0))),1e-30)));
end
fprintf('耗时: LUT 强冰柱 89GHz 首次(含建表) %.2f s / 后续 %.2f s\n', tRT(1,1), median(tRT(2:end,1)));
report=struct('mex_name',mex_name,'mex_md5',p3_file_md5(fullfile(pdir,'mex',[mex_name '.mexa64'])), ...
    'reference_md5',p3_file_md5(fullfile(pdir,'results','p3_softmie_lut_ref.mat')), ...
    'tolerances',ref.tols,'max_abs',max(abs(dTB),[],1),'median_abs',median(abs(dTB),1), ...
    'seg2_pure_habit_bitwise_equal',seg2_equal,'seg2_fallback_rows',seg2_fallback_rows, ...
    'optical_nonnegative',optical_nonnegative,'optical_roundoff_tolerance_m_inv',1e-12,'freqs',freqs,'TB',TB,'dTB',dTB,'tRT',tRT);
report.passed=all(report.max_abs<=ref.tols.maxTB)&&all(report.median_abs<=ref.tols.medTB)&&seg2_equal&&optical_nonnegative;
[~,tag]=fileparts(tempname);report.file=fullfile(pdir,'results',sprintf('softmie_regress_%s_%s.mat',mex_name,tag));
save(report.file,'report','diag','-v7.3');
fprintf('SOFTMIE_REPORT=%s\nmax_abs=%s median_abs=%s seg2_pure_equal=%d pass=%d\n', ...
    report.file,mat2str(report.max_abs,8),mat2str(report.median_abs,8),seg2_equal,report.passed);
assert(report.passed,'P3:LUTRegression','Frozen tolerance or segment isolation failed; report saved, tolerance unchanged.');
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
