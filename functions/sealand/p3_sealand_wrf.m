function W=p3_sealand_wrf(file)
% Discrete land-use classes stay categorical; mask interpolation is not a fraction.
info=ncinfo(file);names={info.Variables.Name};
need={'XLAT','XLONG','LANDMASK','SEAICE','HGT','LU_INDEX'};
assert(all(ismember(need,names)),'SeaLand:SurfaceInput','WRF requires %s',strjoin(need,', '));
W=struct('file',file,'lat',double(ncread(file,'XLAT')),'lon',double(ncread(file,'XLONG')));
for name={'LANDMASK','SEAICE','HGT','LU_INDEX'}
    W.(name{1})=double(ncread(file,name{1}));
end
W.snow_source='unknown';W.snow=nan(size(W.lat));
if ismember('SNOWC',names),W.snow=double(ncread(file,'SNOWC'));W.snow_source='SNOWC';
elseif ismember('SNOWH',names),W.snow=double(ncread(file,'SNOWH'));W.snow_source='SNOWH_positive_diagnostic';end
W.water=NaN;W.lake=NaN;
for name={'ISWATER','ISLAKE'}
    if any(strcmp({info.Attributes.Name},name{1}))
        v=double(ncreadatt(file,'/',name{1}));
        if strcmp(name{1},'ISWATER'),W.water=v;else,W.lake=v;end
    end
end
assert(isfinite(W.water)&&W.water>0&&isfinite(W.lake)&&W.lake>0, ...
    'SeaLand:SurfaceInput','WRF must identify ISWATER and ISLAKE; do not guess water classes');
end
