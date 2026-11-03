function Q=p3_sealand_classify(W,lat,lon)
% One classification rule for both groups. Missing fields never imply ocean.
lat=double(lat(:));lon=double(lon(:));ref=W.lon(1);
x=ref+mod(W.lon-ref+180,360)-180;y=W.lat;lon=ref+mod(lon-ref+180,360)-180;
try
    lm=interp2(y,x,W.LANDMASK,lat,lon,'linear');
    ice=interp2(y,x,W.SEAICE,lat,lon,'linear');
    height=interp2(y,x,W.HGT,lat,lon,'linear');
    lu=interp2(y,x,W.LU_INDEX,lat,lon,'nearest');
    snow=interp2(y,x,W.snow,lat,lon,'nearest');
catch
    F=scatteredInterpolant(x(:),y(:),W.LANDMASK(:),'linear','none');lm=F(lon,lat);
    F.Values=W.SEAICE(:);ice=F(lon,lat);F.Values=W.HGT(:);height=F(lon,lat);
    F.Method='nearest';F.Values=W.LU_INDEX(:);lu=F(lon,lat);F.Values=W.snow(:);snow=F(lon,lat);
end
n=numel(lat);reason=repmat({''},n,1);type=zeros(n,1,'uint8');
good=isfinite(lm)&lm>=0&lm<=1&isfinite(ice)&ice>=0&ice<=1&isfinite(height)&isfinite(lu);
reason(~good)={'surface_missing_or_outside'};
sea=good&lm<=.5;land=good&lm>.5;
type(sea)=1;type(land)=2;
lake=good&lu==W.lake;type(lake)=4;reason(lake)={'inland_water_unsupported'};
iceflag=good&~lake&ice>0;type(iceflag)=3;reason(iceflag)={'sea_ice_unsupported'};
unknown=sea&~lake&~iceflag&lu~=W.water;type(unknown)=0;reason(unknown)={'water_class_unconfirmed'};
% WRF snow cover describes the scene, not a correction to the monthly atlas.
snowflag=land&~lake&~iceflag&isfinite(snow)&snow>0;
Q=struct('type',type,'valid',type==1|type==2,'reason',{reason}, ...
    'height_m',height,'snow',snow,'snow_present',snowflag, ...
    'snow_source',W.snow_source,'coastal',good&lm>0&lm<1,'landmask_interpolated',lm);
end
