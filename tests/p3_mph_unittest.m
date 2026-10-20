function R = p3_mph_unittest()
% p3_mph_unittest  MPH 实验 mex 接口单元验证与回归 (代表柱 267,32 @ 89 GHz)
%   A. 新模式关闭 (17 输入): MPH mex vs 冻结 L3 mex — TB 与 diag 逐位一致
%   B. 新模式开启 (18 输入, seg4_id 完全复制 S3 规则): TB/层光学 vs L3 逐位一致
%   C. 单层更改 (lv10 seg4 -> habit 6): 仅该层 seg4 光学变化, 其余逐位不变
%   D. 非法输入可预测报错 (不返回静默 TB)
%   E. nh=9 边界: 逐层 ID 循环 1..9, habit_id 与输入一致
% 目标: 逐位一致 (TB: 双精度相等; diag: 文本解析后相等)。不符即报告, 不放松容差。
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fileparts(mfilename('fullpath'))); addpath(fullfile(pdir,'functions')); addpath(fullfile(pdir,'mex'));
addpath(fullfile(pdir,'functions','vendor'));
P2=load(fullfile(pdir,'data','habit_lut_p2.mat'));
L4=load(fullfile(pdir,'data','habit_lut_L4.mat'));
MP=load(fullfile(pdir,'data','habit_selection_map_L3.mat')); map=MP.map;
sel_map=zeros(4,11);
sel_map(1,:)=[1,1,map.seg2_edges(1),map.seg2_habit(1),map.seg2_habit(2),0, ...
  0,map.seg2_fallback,map.seg2_valid(1),map.seg2_valid(2),0];
sel_map(2,:)=[0,2,map.seg4_edges(1),map.seg4_habit(1),map.seg4_edges(2),map.seg4_habit(2), ...
  map.seg4_habit(3),map.seg4_fallback,map.seg4_valid(1),map.seg4_valid(2),map.seg4_rho_rime_thr];
sel_map(3,:)=[2,2,map.ensemble_seg2(1),map.ensemble_seg2(2),0,0, ...
  map.ensemble_seg2_habit(1),map.ensemble_seg2_habit(2),0,0,0];
sel_map(4,:)=[2,2,map.ensemble_seg4(1),map.ensemble_seg4(2),0,0, ...
  map.ensemble_seg4_habit(1),map.ensemble_seg4_habit(2),0,0,0];
orbit=407; nstr=8; nsang=9; nz=60; scf=0; f=89; instr=[f 0 0 200 0.05];
S=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');
atmi=S.atmosphere_inputs; apS=S.atmos_param;
A=load(fullfile(pdir,'data','p3_psd_branch_audit.mat')); tab=A.tab;
F5=load(fullfile(pdir,'data','fastem_5.mat')); fff=fieldnames(F5); f5=F5.(fff{1});
fv=267; li=32;
T_59=squeeze(atmi(fv,li,2:60,3)); p_59=squeeze(atmi(fv,li,2:60,2))*100;
q_59=map60(apS{7}(fv,li,:)); N_59=map60(apS{9}(fv,li,:));
qr_59=map60(apS{10}(fv,li,:)); br_59=map60(apS{22}(fv,li,:));
qv_59=map60(apS{5}(fv,li,:));
Rr=P3_PSD_reconstruct(q_59,N_59,qr_59,br_59,T_59,p_59,qv_59, ...
    zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab,struct(),NaN(59,1));
p3in=zeros(60,5); kk=find(Rr.ok);
p3in(kk+1,1)=Rr.mu(kk); p3in(kk+1,2)=Rr.lam(kk); p3in(kk+1,3)=Rr.n0_mass(kk).*Rr.rho_dry(kk);
p3in(kk+1,4)=Rr.Frime(kk); p3in(kk+1,5)=Rr.rho_rime(kk);
TSK=apS{14}(fv,li); u10=apS{12}(fv,li); v10=apS{13}(fv,li); sss=apS{19}(fv,li);
ang=0:10:80; ss=zeros(9,3);
for ai=1:9
  [~,refl]=calcemis(f,ang(ai),0,1,[TSK f5],[u10 v10],sss);
  ss(ai,:)=[ang(ai) refl(1) refl(2)];
end
atm=squeeze(atmi(fv,li,:,:));
zen=C_zen(fv,li);
rdir=tempname(fullfile(pdir,'scratch'));
if ~exist(rdir,'dir'), mkdir(rdir); end
P=struct('fov',fv,'line',li,'p3in',p3in,'atm',atm,'surf',ss,'zen',zen);
res=struct(); nrt=0;

% 公共参数
LUTp2=P2.habit_lut; GCp2=P2.gcorr_lut;
LUT9=L4.habit_lut; GC9=L4.gcorr_lut;

% ---- A. 17 输入回归 (新模式关闭) ----
fprintf('=== A. 17 输入: MPH mex (关闭) vs 冻结 L3 mex ===\n');
cd(rdir);
[oA1{1:8}]=mex_matlab_mrt_P3ICE_L3(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUTp2,GCp2,[1 0 0 0],sel_map);
dA1=parsehabit('dotlrt_p3habit_diag.txt');
[oA2{1:8}]=mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUTp2,GCp2,[1 0 0 0],sel_map);
dA2=parsehabit('dotlrt_p3habit_diag.txt');
nrt=nrt+2;
Aok=true; for oi=1:8, if ~isequal(oA1{oi},oA2{oi}), Aok=false; fprintf('  [A] 输出%d 不一致! L3=%s MPH=%s\n', oi, mat2str(oA1{oi}(1:min(3,end))), mat2str(oA2{oi}(1:min(3,end)))); end; end
Adiag=diageq(dA1,dA2);
res.A=struct('TB_ok',Aok,'diag_ok',Adiag);
fprintf('[A] TB 逐位一致: %s | diag 逐位一致: %s | RT=%d\n', tf(Aok),tf(Adiag),2);

% ---- B. 18 输入, seg4_id 完全复制 S3 规则 ----
fprintf('\n=== B. 18 输入: 逐层复制 S3 规则 ===\n');
seg4id_B=zeros(60,1);
for lv=1:59
  fr=p3in(lv+1,4); rr=p3in(lv+1,5);
  seg4id_B(lv+1)=s3habit(fr,rr);
end
cd(rdir);
[oB{1:8}]=mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,seg4id_B);
dB=parsehabit('dotlrt_p3habit_diag.txt');
nrt=nrt+1;
Bok=true; for oi=1:8, if ~isequal(oA1{oi},oB{oi}), Bok=false; end; end
Bdiag=diageq(dA1,dB);
Bhab=isequal(dB.habit,dA1.habit);
Bfb=all(dB.mph_fb==0);
res.B=struct('TB_ok',Bok,'diag_ok',Bdiag,'habit_ok',Bhab,'mph_fb_all0',Bfb);
fprintf('[B] TB 逐位一致: %s | diag 逐位一致: %s | habit_id 一致: %s | mph_fb 全 0: %s | RT=%d\n', ...
  tf(Bok),tf(Bdiag),tf(Bhab),tf(Bfb),1);

% ---- C. 单层更改 (lv10 seg4 -> habit 6 LargeBlock) ----
fprintf('\n=== C. 单层更改: lv10 seg4 -> habit 6 ===\n');
seg4id_C=seg4id_B; seg4id_C(11)=6;
cd(rdir);
[oC{1:8}]=mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,seg4id_C);
dC=parsehabit('dotlrt_p3habit_diag.txt');
nrt=nrt+1;
% 仅 lv10 seg4 行与 lv10 层合计(seg0)行变化; 其他层全行 + lv10 seg1/2/3 逐位不变
iB10=dB.lv==10 & dB.seg==4; iC10=dC.lv==10 & dC.seg==4;
iB0=dB.lv==10 & dB.seg==0; iC0=dC.lv==10 & dC.seg==0;
chgB=iB10|iB0; chgC=iC10|iC0;
otherB=~chgB; otherC=~chgC;
Crest=diageq(substruct(dB,otherB),substruct(dC,otherC));
Cchg=~diageq(substruct(dB,iB10),substruct(dC,iC10));
Ctot=~diageq(substruct(dB,iB0),substruct(dC,iC0));
Chab=dC.habit(iC10)==6 && numel(find(iC10))==1;
CTB=~isequal(oA1{1},oC{1});
res.C=struct('rest_ok',Crest,'seg4_10_changed',Cchg,'seg0_10_changed',Ctot,'habit6_ok',Chab,'TB_changed',CTB,'dTB',oC{1}(1)-oA1{1}(1));
fprintf('[C] 其余行逐位不变: %s | lv10 seg4 行变化: %s | lv10 seg0 行变化: %s | habit_id=6: %s | TB 变化: %s (dTB=%+.6f) | RT=%d\n', ...
  tf(Crest),tf(Cchg),tf(Ctot),tf(Chab),tf(CTB),oC{1}(1)-oA1{1}(1),1);

% ---- D. 非法输入报错 (不返回静默 TB) ----
fprintf('\n=== D. 非法输入 ===\n');
errs={};
% D1 nh=10
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,zeros(40,47,10),GC9,[1 0 0 1],sel_map,seg4id_B),'nh=10'};
% D2 列数非 47 倍数
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,zeros(40,46,9),GC9,[1 0 0 1],sel_map,seg4id_B),'cols!=47*nh'};
% D3 行数 39
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,zeros(39,47,9),GC9,[1 0 0 1],sel_map,seg4id_B),'rows!=40'};
% D4 seg4_id 长度 59
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,seg4id_B(1:59)),'seg4_id 长度 59'};
% D5 seg4_id 越界 12
sg=seg4id_B; sg(11)=12;
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,sg),'seg4_id=12>nh'};
% D6 seg4_id 非整数
sg=seg4id_B; sg(11)=0.5;
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,sg),'seg4_id 非整数'};
% D7 LUT NaN
Lbad=LUT9; Lbad(3,3,2)=NaN;
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,Lbad,GC9,[1 0 0 1],sel_map,seg4id_B),'LUT NaN'};
% D8 Dmax 非单调
Lbad=LUT9; Lbad(3,1,2)=Lbad(5,1,2);
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,Lbad,GC9,[1 0 0 1],sel_map,seg4id_B),'Dmax 非单调'};
% D9 频率越界
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,[300 0 0 200 0.05],nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,seg4id_B),'freq=300'};
% D10 mph=1 & habit_flag=0
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,0,LUT9,GC9,[1 0 0 1],sel_map,seg4id_B),'habit_flag=0'};
% D11 mph=1 & ens=1
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 1 1],sel_map,seg4id_B),'ens=1'};
% D12 mph=1 & sel=0
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[0 0 0 1],sel_map,seg4id_B),'sel=0'};
% D13 l3f(4)=2
errs{end+1}={@() mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 2],sel_map,seg4id_B),'l3f(4)=2'};
nDok=0; nDtot=0;
for e=1:numel(errs)
  nDtot=nDtot+1;
  try
    [oD{1:8}]=errs{e}{1}();  %#ok<NASGU>
    fprintf('  [D] %-18s 未报错! (违规)\n', errs{e}{2});
  catch ME
    nDok=nDok+1;
    fprintf('  [D] %-18s 报错: %s\n', errs{e}{2}, ME.message);
  end
end
res.D=struct('ok',nDok,'total',nDtot);
fprintf('[D] 非法输入报错 %d/%d\n', nDok, nDtot);

% ---- E. nh=9 边界: 逐层 ID 循环 ----
fprintf('\n=== E. nh=9: 逐层 ID 循环 1..9 ===\n');
seg4id_E=mod((0:59)',9)+1;
cd(rdir);
[oE{1:8}]=mex_matlab_mrt_P3ICE_MPH(orbit,zen,1,instr,nstr,nsang,ss,nz,atm,scf,1,p3in,1,LUT9,GC9,[1 0 0 1],sel_map,seg4id_E);
dE=parsehabit('dotlrt_p3habit_diag.txt');
nrt=nrt+1;
okE=true;
for lv=1:59
  j=find(dE.lv==lv & dE.seg==4,1);
  if isempty(j), continue; end
  if dE.habit(j)~=seg4id_E(lv+1), okE=false; fprintf('  lv%d: habit=%d 期望 %d\n', lv, dE.habit(j), seg4id_E(lv+1)); end
end
res.E=struct('id_ok',okE,'TB_finite',all(isfinite(oE{1})));
fprintf('[E] 逐层 habit_id 与输入一致: %s | TB 有限: %s | RT=%d\n', tf(okE), tf(all(isfinite(oE{1}))),1);

res.total_rt=nrt;
fprintf('\n=== 单元验证 RT 合计: %d (A=2, B=1, C=1, D=0, E=1) ===\n', nrt);
save(fullfile(pdir,'results','p3_mph_unittest.mat'),'res','-v7.3');
R=res;
end

function h=s3habit(fr,rr)
if fr<0.4, h=1;
elseif fr<0.8, h=3;
else
  if rr>=600, h=2; else, h=3; end
end
end

function s=substruct(d,idx)
s=struct('lv',d.lv(idx),'seg',d.seg(idx),'habit',d.habit(idx),'Iseg',d.Iseg(idx), ...
  'r',d.r(idx),'Kab0',d.Kab0(idx),'Ksca0',d.Ksca0(idx),'g0',d.g0(idx), ...
  'Kab',d.Kab(idx),'Ksca',d.Ksca(idx),'g',d.g(idx),'fb',d.fb(idx));
end

function ok=diageq(a,b)
if numel(a.lv)~=numel(b.lv), ok=false; return; end
ok=isequal(a.lv,b.lv)&&isequal(a.seg,b.seg)&&isequal(a.habit,b.habit) ...
  &&isequal(a.Iseg,b.Iseg)&&isequal(a.r,b.r)&&isequal(a.Kab0,b.Kab0) ...
  &&isequal(a.Ksca0,b.Ksca0)&&isequal(a.g0,b.g0)&&isequal(a.Kab,b.Kab) ...
  &&isequal(a.Ksca,b.Ksca)&&isequal(a.g,b.g)&&isequal(a.fb,b.fb);
end

function s=parsehabit(f)
H=importdata(f);
if isstruct(H)
  names=strsplit(strtrim(strrep(H.textdata{1},'#','')));
  H=H.data;
else
  fid=fopen(f); hdr=fgetl(fid); fclose(fid);
  names=strsplit(strtrim(strrep(hdr,'#','')));
end
i0=find(strcmp(names,'level'),1);
names=names(i0:end);
get=@(nm) find(strcmp(names,nm),1);
s.lv=H(:,get('level')); s.seg=H(:,get('seg')); s.habit=H(:,get('habit_id'));
s.Icov=H(:,get('IP3cov')); s.Ihab=H(:,get('Ihabcov')); s.Iseg=H(:,get('IP3seg'));
s.r=H(:,get('r')); s.fb=H(:,get('fb_mfrac'));
s.Kab0=H(:,get('Kab0')); s.Ksca0=H(:,get('Ksca0')); s.g0=H(:,get('g0'));
s.Kab=H(:,get('Kab')); s.Ksca=H(:,get('Ksca')); s.g=H(:,get('g'));
if any(strcmp(names,'mph_fb')), s.mph_fb=H(:,get('mph_fb')); else, s.mph_fb=zeros(size(s.lv)); end
end

function z=map60(x59)
z=zeros(59,1); z(1)=x59(1);
for l=2:59, z(l)=0.5*(x59(l-1)+x59(l)); end
end

function z=C_zen(fv,li)
C=load(fullfile(pdir,'data','obschain_cache_v1.mat')); C=C.C;
z=C.obs.Zen(fv,li);
end

function s=tf(x)
if x, s='通过'; else, s='失败'; end
end
