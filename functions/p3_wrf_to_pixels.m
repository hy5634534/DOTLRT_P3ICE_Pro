function A = p3_wrf_to_pixels(WRFfile, lat, lon, txtdir)
% p3_wrf_to_pixels  WRF -> 指定像元的大气剖面 (生产链公式的 MATLAB 复刻, 无 NCL 依赖)
%
% 复刻内容 (与 DOTLRT_Read_WRFfile_interp_FY3 + wrf_ncl_process.ncl 等价):
%   Temperature/RHumidity: 从 NCL .txt 直接加载 (WRF 原始 T 为扰动位温 theta=T+300,
%     上层大值物理正确; NCL tk = 位温->气温换算 T_air=theta*(p/100000)^(Rd/Cp),
%     21 点验证一致 <=0.31 K; RT 需要气温, 故 T/RH 走 NCL .txt 路径)
%   Pressure    = (P+PB)*0.01 [hPa]                (NCL "pressure", 已验证一致)
%   Height      = 0.5*(PH+PHB)/9.81 交错层平均 [m] (NCL "z" 质量层, 已验证一致)
%   RH          = 100*qv/qvs, qvs=0.622*es/(p-es), es=Bolton (NCL wrf_rh 近似等价)
%   VaporDensity= (RH/100)*es_gg/(rvap*T) [g/m^3], es_gg=Goff-Gratch (mb), rvap=0.01*R/mvap
%      -- 与生产函数 L66-71 公式一致
% 插值: interp2(XLAT, XLONG, f, lat, lon, 'linear') 逐层; NaN (WRF 域外) -> 'nearest' 最近格点,
%   像素级打标 (A.outside)。生产 POES_observation_interp1 的邻列拷贝填充对孤立像元不可用,
%   本函数用最近格点替代并记录 (仅影响域外像元)。
% 输出 A: cell 与生产 atmos_param 同布局 (供 DOTLRT_atmosphere_inputs 直接使用):
%   {1}=P {2}=T {4}=VaporDensity {5}=QVAPOR {6}=QCLOUD {7}=QICE {8}=QRAIN {9}=QNICE
%   {10}=QIR {22}=QIB {11}=Height {12}=U10 {13}=V10 {14}=TSK {16}=landmask(0/1) {20}=Times
%   A.outside = 每像元是否用到 nearest 回退
if nargin<4, error('usage: p3_wrf_to_pixels(WRFfile, lat, lon, txtdir)'); end
lat=lat(:); lon=lon(:);
XLAT=double(ncread(WRFfile,'XLAT')); XLONG=double(ncread(WRFfile,'XLONG'));
[nx,ny,~]=size(XLAT);
P=double(ncread(WRFfile,'P')); PB=double(ncread(WRFfile,'PB'));
PH=double(ncread(WRFfile,'PH')); PHB=double(ncread(WRFfile,'PHB'));
Times=ncread(WRFfile,'Times');
% T/RH 走 NCL .txt (与生产同路径); persistent 缓存避免重复 load 大文件
persistent CACHE_T CACHE_R CACHE_KEY
tt=strtrim(char(Times(:))');
tfile=fullfile(txtdir,['modelTemperature',tt,'.txt']);
rfile=fullfile(txtdir,['modelRHumidity',tt,'.txt']);
key=[txtdir tt p3_file_md5(tfile) p3_file_md5(rfile)];
if isempty(CACHE_KEY) || ~strcmp(CACHE_KEY,key)
  mT=load(tfile);
  CACHE_T=reshape(mT,599,599,59);
  mR=load(rfile);
  CACHE_R=reshape(mR,599,599,59);
  CACHE_KEY=key;
end
TK=CACHE_T;                       % [K] (NCL tk, 已验证顶层为物理值)
RH=CACHE_R;                       % [%]
Pfull=(P+PB)*0.01;               % [hPa]
zstag=(PH+PHB)/9.81;             % [m] 交错层
H=0.5*(zstag(:,:,1:end-1)+zstag(:,:,2:end));   % 质量层 [m]
QV=double(ncread(WRFfile,'QVAPOR')); QC=double(ncread(WRFfile,'QCLOUD'));
QR=double(ncread(WRFfile,'QRAIN')); QI=double(ncread(WRFfile,'QICE'));
QN=double(ncread(WRFfile,'QNICE')); QIr=double(ncread(WRFfile,'QIR'));
QIb=double(ncread(WRFfile,'QIB'));
TSK=double(ncread(WRFfile,'TSK')); U10=double(ncread(WRFfile,'U10'));
V10=double(ncread(WRFfile,'V10')); LM=double(ncread(WRFfile,'LANDMASK'));
% VaporDensity (生产公式 L66-71): es_gg (mb)
R=8.314510; mdry=28.96415; mvap=18.01528; rvap=0.01*R/mvap;
y=373.16./TK;
esgg=-7.90298*(y-1)+5.02808*log10(y)-1.3816e-7*(10.^(11.344*(1-1./y))-1)+8.1328e-3*(10.^(-3.49149*(y-1))-1)+log10(1013.246);
esgg=10.^esgg;
e=RH/100.*esgg;
VD=e./(rvap*TK);                 % [g/m^3]
% 插值
np=numel(lat);
outside=false(np,1);
interp3=@(f) p3i3(f,XLAT,XLONG,lat,lon,outside);
P3=interp3(Pfull); T3=interp3(TK); H3=interp3(H); VD3=interp3(VD);
QV3=interp3(QV); QC3=interp3(QC); QR3=interp3(QR); QI3=interp3(QI);
QN3=interp3(QN); QIr3=interp3(QIr); QIb3=interp3(QIb);
[TSK3,o1]=p3i2(TSK,XLAT,XLONG,lat,lon); [U3,o2]=p3i2(U10,XLAT,XLONG,lat,lon);
[V3,o3]=p3i2(V10,XLAT,XLONG,lat,lon); [LM3,o4]=p3i2(LM,XLAT,XLONG,lat,lon);
outside=outside|o1|o2|o3|o4;
LM3=double(LM3>0.5);
A=struct('ap',{cell(1,22)},'outside',outside);
A.ap{1}=P3; A.ap{2}=T3; A.ap{4}=VD3; A.ap{5}=QV3; A.ap{6}=QC3; A.ap{7}=QI3; A.ap{8}=QR3; A.ap{9}=QN3;
A.ap{10}=QIr3; A.ap{22}=QIb3; A.ap{11}=H3; A.ap{12}=U3; A.ap{13}=V3; A.ap{14}=TSK3; A.ap{16}=LM3;
A.ap{20}=Times;
end

function out=p3i3(f,XLAT,XLONG,lat,lon,outside)
np=numel(lat); nz=size(f,3);
out=zeros(np,1,nz);
for k=1:nz
  [out(:,1,k),fo]=p3i2(f(:,:,k),XLAT,XLONG,lat,lon);
  outside=outside|fo;
end
end

function [out,fo]=p3i2(f,XLAT,XLONG,lat,lon)
out=interp2(XLAT,XLONG,f,lat,lon,'linear');
fo=isnan(out);
if any(fo(:))
  % Same interpolation as the scalar fallback, evaluated in one batch. This
  % avoids rebuilding a 599x599 interpolator separately for every exterior pixel.
  out(fo)=interp2(XLAT,XLONG,f,lat(fo),lon(fo),'nearest');
end
out=out(:);
fo=fo(:);
end
