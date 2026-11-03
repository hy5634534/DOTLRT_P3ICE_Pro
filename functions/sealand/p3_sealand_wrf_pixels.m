function A=p3_sealand_wrf_pixels(D,lat,lon,Q)
% General horizontal grids; 59 mass levels, one time. No change to RT physics.
% Native TK/RH follows NCAR wrf-python DCOMPUTETK/DCOMPUTERH:
% https://github.com/NCAR/wrf-python/blob/develop/fortran/wrf_user.f90
lat=double(lat(:));lon=double(lon(:));np=numel(lat);file=D.wrf;
XLAT=double(ncread(file,'XLAT'));XLONG=double(ncread(file,'XLONG'));
ref=XLONG(1);XLONG=ref+mod(XLONG-ref+180,360)-180;lon=ref+mod(lon-ref+180,360)-180;
P=double(ncread(file,'P'))+double(ncread(file,'PB'));
assert(size(P,3)==59&&numel(P)==numel(XLAT)*59,'P3:VerticalLayers','Requires one WRF time with 59 mass levels');
QV=double(ncread(file,'QVAPOR'));
if isempty(D.thermo_files)
    theta=double(ncread(file,'T'))+300;
    TK=theta.*(P/100000).^(287/1004.5);
    es=6.112*exp(17.67*(TK-273.15)./(TK-29.65));
    qvs=.622*es./(.01*P-(1-.622)*es);
    RH=100*max(0,min(1,QV./qvs));source='NCAR_WRF_TK_RH';
else
    sz=size(P);a=load(D.thermo_files{1});b=load(D.thermo_files{2});
    assert(numel(a)==numel(P)&&numel(b)==numel(P),'P3:ThermoShape','Temperature/RH TXT dimensions do not match this WRF');
    TK=reshape(a,sz);RH=reshape(b,sz);source='paired_NCL_TXT';
end
PH=double(ncread(file,'PH'))+double(ncread(file,'PHB'));
assert(size(PH,3)==60,'P3:VerticalLayers','WRF staggered height must have 60 levels');
H=.5*(PH(:,:,1:end-1)+PH(:,:,2:end))/9.81;
y=373.16./TK;
esgg=-7.90298*(y-1)+5.02808*log10(y)-1.3816e-7*(10.^(11.344*(1-1./y))-1)+ ...
    8.1328e-3*(10.^(-3.49149*(y-1))-1)+log10(1013.246);
VD=(RH/100.*10.^esgg)./((.01*8.314510/18.01528)*TK);
% Keep the established rectangular-grid interpolation; support curvilinear
% grids with one reusable triangulation when interp2 cannot represent them.
F=[];
try,interp2(XLAT,XLONG,zeros(size(XLAT)),lat,lon,'linear');
catch,F=scatteredInterpolant(XLAT(:),XLONG(:),zeros(numel(XLAT),1),'linear','none');end
ap=cell(1,22);ap{1}=interp(P*.01);ap{2}=interp(TK);ap{4}=interp(VD);ap{5}=interp(QV);
names={'QCLOUD','QICE','QRAIN','QNICE','QIR','QIB','TSK','U10','V10','LANDMASK'};
slots=[6 7 8 9 10 22 14 12 13 16];
for k=1:numel(names),ap{slots(k)}=interp(double(ncread(file,names{k})));end
ap{11}=interp(H);ap{16}=double(ap{16}>.5);ap{20}=ncread(file,'Times');
ap{19}=nan(np,1);sea=Q.type==1;
if any(sea),ap{19}(sea)=p3_scene_salinity(D,lat(sea),lon(sea));end
outside=false(np,1);
for k=[1 2 4:11 14 16 22]
    outside=outside|any(~isfinite(reshape(ap{k},np,[])),2);
end
A=struct('ap',{ap},'outside',outside,'thermodynamic_source',source);

    function out=interp(field)
        nz=size(field,3);out=nan(np,1,nz);
        for z=1:nz
            if isempty(F),v=interp2(XLAT,XLONG,field(:,:,z),lat,lon,'linear');
            else,vv=field(:,:,z);F.Values=vv(:);v=F(lat,lon);end
            out(:,1,z)=v(:);
        end
    end
end
