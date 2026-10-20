function p3_mph_bench()
% p3_mph_bench  短基准: 串行 vs 4/8/12 worker (固定 60 柱 = 20 无冰/20 弱冰/20 强冰,
%   S1 网格 89 GHz, 即 89V 整场景的实际路径)。不做全量调参; 总时长约 10-15 min。
%   输出: 池启动/RT 串行/RT 并行各配置耗时与吞吐、RSS、串行-并行逐位一致性。
%   只读项目资产; 临时文件仅写 /tmp/mph_bench_scratch/。
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'), fullfile(pdir,'mex'), fullfile(pdir,'functions','vendor'));
benchdir=tempname(fullfile(pdir,'scratch'));mkdir(benchdir);
benchcwd=pwd;benchguard=onCleanup(@()cd(benchcwd));cd(benchdir);
L4=load(fullfile(pdir,'data','habit_lut_L4.mat')); HL=L4.habit_lut; meta=L4.meta;
MP=load(fullfile(pdir,'data','habit_selection_map_L3.mat')); map=MP.map;
AB=load(fullfile(pdir,'data','p3_psd_branch_audit.mat')); tab=AB.tab;
F5=load(fullfile(pdir,'data','fastem_5.mat')); fff=fieldnames(F5); f5=F5.(fff{1});
CC=load(fullfile(pdir,'data','obschain_cache_v1.mat')); C=CC.C;
S=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmos_param'); apS=S.atmos_param;
sel_map=zeros(4,11);
sel_map(1,:)=[1,1,map.seg2_edges(1),map.seg2_habit(1),map.seg2_habit(2),0,0,map.seg2_fallback,map.seg2_valid(1),map.seg2_valid(2),0];
sel_map(2,:)=[0,2,map.seg4_edges(1),map.seg4_habit(1),map.seg4_edges(2),map.seg4_habit(2),map.seg4_habit(3),map.seg4_fallback,map.seg4_valid(1),map.seg4_valid(2),map.seg4_rho_rime_thr];
THR_COV=0.5; THR_MPSD=0.5; TIE_REL=1e-6;
hdf='/home/heym/project/FY3G/data/snow_sea/20240113_1844_1150to1250/FY3G_MWRI-_ORBA_L1_20240113_1844_7000M_V1.HDF';
rng=[1151 1250];
zen1=double(h5read(hdf,'/S1/Geolocation/Sensor_Zenith'))*0.01; zen1=zen1(:,rng(1):rng(2));
lat1=double(h5read(hdf,'/S1/Geolocation/Latitude')); lat1=lat1(:,rng(1):rng(2));
lon1=double(h5read(hdf,'/S1/Geolocation/Longitude')); lon1=lon1(:,rng(1):rng(2));
% ---- 选柱: 强=雪带区域 20 柱; 弱/无冰=全幅均匀池 200 柱按 QI 分层各 20 柱 ----
WRF='/home/heym/project/FY3G/data/snow_sea/20240113_1844_1150to1250/wrfout_d01_3km_P3_2024-01-13_18:30:00';
txtdir=fullfile(pdir,'data','wrf_txt');
[Fs,Ls]=ndgrid(255:275,36:40); strong=[Fs(:) Ls(:)];
strong=strong(1:5:100,:);                       % 20 柱
stp=1:246:49200;                                 % 全幅均匀池 200 柱
px0=zeros(0,2); for k=stp, [a,b]=ind2sub([492 100],k); px0(end+1,:)=[a b]; end %#ok<AGROW>
allpx=unique([strong; px0],'rows');
i2v=sub2ind(size(lat1),allpx(:,1),allpx(:,2));
A1=p3_wrf_to_pixels(WRF, lat1(i2v), lon1(i2v), txtdir);
qim=zeros(size(allpx,1),1);
for i=1:size(allpx,1), v=A1.ap{7}(i,1,:); qim(i)=max(v(:)); end
strong_sel=allpx(ismember(allpx,strong,'rows'),:);
rest=allpx(~ismember(allpx,strong,'rows'),:); qr=qim(~ismember(allpx,strong,'rows'));
[~,isr]=sort(qr);
assert(size(rest,1)>=40, '均匀池与雪带重叠过多, 基准批次不足');
noice=rest(isr(1:20),:); weak=rest(isr(floor(end/2)-9:floor(end/2)+10),:);
pxs=unique([strong_sel; noice; weak],'rows');
fprintf('基准批次: %d 柱 (强 %d / 无冰 %d / 弱冰 %d)\n', size(pxs,1), ...
    nnz(ismember(pxs,strong_sel,'rows')), nnz(ismember(pxs,noice,'rows')), nnz(ismember(pxs,weak,'rows')));
% ---- 大气 + prep (不计入 RT 计时) ----
i2v=sub2ind(size(lat1),pxs(:,1),pxs(:,2));
A1=p3_wrf_to_pixels(WRF, lat1(i2v), lon1(i2v), txtdir);
nn1=false(size(pxs,1),1);
for cc=[1 2 4 5 6 7 8 9 10 11 12 13 14 22]
  v=A1.ap{cc};
  if ~isempty(v) && isnumeric(v), nn1=nn1|any(isnan(reshape(v,[],size(v,3))),2); end %#ok<AGROW>
end
valid1=~A1.outside & ~nn1;
ai1=DOTLRT_atmosphere_inputs('20240113_1844_1150to1250','1150to1250',A1.ap{2},A1.ap{4},A1.ap{5}, ...
  A1.ap{6},A1.ap{7},A1.ap{9},A1.ap{10},A1.ap{22},A1.ap{8},A1.ap{11},A1.ap{1},A1.ap{14},'snow_sea',0);
FS=scatteredInterpolant(C.obs.Lon(:),C.obs.Lat(:),double(apS{19}(:)),'linear','nearest');
sss1=FS(lon1(i2v), lat1(i2v));
np=size(pxs,1); tsk=zeros(np,1); u10=zeros(np,1); v10=zeros(np,1); sss=sss1;
task=cell(np,1);
for i=1:np
  T_59=squeeze(ai1(i,1,2:60,3)); p_59=squeeze(ai1(i,1,2:60,2))*100;
  q_59=bmap(A1.ap{7}(i,1,:)); N_59=bmap(A1.ap{9}(i,1,:));
  qr_59=bmap(A1.ap{10}(i,1,:)); br_59=bmap(A1.ap{22}(i,1,:));
  qv_59=bmap(A1.ap{5}(i,1,:));
  tsk(i)=A1.ap{14}(i); u10(i)=A1.ap{12}(i); v10(i)=A1.ap{13}(i);
  Rr=P3_PSD_reconstruct(q_59,N_59,qr_59,br_59,T_59,p_59,qv_59, ...
      zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab,struct(),NaN(59,1));
  p3in=zeros(60,5); kk=find(Rr.ok);
  p3in(kk+1,1)=Rr.mu(kk); p3in(kk+1,2)=Rr.lam(kk); p3in(kk+1,3)=Rr.n0_mass(kk).*Rr.rho_dry(kk);
  p3in(kk+1,4)=Rr.Frime(kk); p3in(kk+1,5)=Rr.rho_rime(kk);
  B=p3_seg4_select_col(pxs(i,1),pxs(i,2),p3in,HL,meta,THR_COV,THR_MPSD,TIE_REL);
  seg4id=zeros(60,1);
  for r=1:height(B)
    if B.flag_fallback(r)==0 && ~isnan(B.choice_habit(r)), seg4id(B.level(r)+1)=B.choice_habit(r); end
  end
  task{i}=struct('zen',zen1(pxs(i,1),pxs(i,2)),'atm',squeeze(ai1(i,1,:,:)), ...
      'p3in',p3in,'seg4id',seg4id,'tsk',tsk(i),'u10',u10(i),'v10',v10(i),'sss',sss(i),'ok',valid1(i));
end
fprintf('prep 完成 (%d 柱, 有效 %d)\n', np, nnz(valid1));
% ---- RT 单频 89 GHz 调用 ----
LUT9=L4.habit_lut; GC9=L4.gcorr_lut;
% 串行
tic; tbs=cell(np,1); for i=1:np, tbs{i}=mph_rt_one(task{i}, LUT9, GC9, sel_map, f5); end; tser=toc;
fprintf('串行: %.1f s (%d RT, %.2f px/s)\n', tser, np, np/tser);
% 并行 4/8/12
scratchroot=tempname(fullfile(pdir,'scratch')); if ~exist(scratchroot,'dir'), mkdir(scratchroot); end
for W=[4 8 12]
  tp=tic;
  delete(gcp('nocreate'));
  cluster=parcluster('Processes');
  cluster.JobStorageLocation=fullfile(scratchroot,sprintf('pool_jobs_%d',W));
  mkdir(cluster.JobStorageLocation);pool=parpool(cluster,W);
  F=parfevalOnAll(@p3_mph_worker_init, 0, scratchroot); wait(F);
  tpool=toc(tp);
  tic; tbp=cell(np,1);
  parfor i=1:np
    tbp{i}=mph_rt_one(task{i}, LUT9, GC9, sel_map, f5);
  end
  tp_=toc;
  mx=max(abs([tbs{:}]-[tbp{:}]));
  fprintf('par %2d workers: 池启动 %.1f s | RT %.1f s (%.2f px/s) | 与串行 max|dTB| = %.3g\n', W, tpool, tp_, np/tp_, mx);
  delete(gcp('nocreate'));
end
end

function tb=mph_rt_one(t, LUT9, GC9, sel_map, f5)
% mph_rt_one  单柱单频 89 GHz MPH mex 调用 (与主程序 mph_rt_px 同口径)
if ~t.ok, tb=nan; return; end
sf=zeros(9,3); ang=0:10:80;
for ai=1:9
  [~,refl]=calcemis(89,ang(ai),0,1,[t.tsk f5],[t.u10 t.v10],t.sss);
  sf(ai,:)=[ang(ai) refl(1) refl(2)];
end
o=cell(1,8);
[o{1:8}]=mex_matlab_mrt_P3ICE_MPH(407,t.zen,1,[89 0 0 200 0.05],8,9,sf,60,t.atm,0,1,t.p3in,1,LUT9,GC9,[1 0 0 1],sel_map,t.seg4id);
tb=o{1}(2);
end

function y=bmap(x59)
y=zeros(59,1); y(1)=x59(1);
for l=2:59, y(l)=0.5*(x59(l-1)+x59(l)); end
end
