function [nr,report]=liquid_psd_input(D,tasks)
% Number concentration uses exactly the liquid-mass density and layer mapping.
file=D.wrf;info=ncinfo(file,'QNRAIN');
assert(isequal({info.Dimensions.Name},{'west_east','south_north','bottom_top','Time'}));
raininfo=ncinfo(file,'QRAIN');assert(isequal([info.Dimensions.Length],[raininfo.Dimensions.Length]));
u=ncreadatt(file,'QNRAIN','units');assert(strcmp(strtrim(u),'kg(-1)'),'P3:RainUnits','QNRAIN must be per kg dry air');
lat=cellfun(@(t)t.lat,tasks);lon=cellfun(@(t)t.lon,tasks);
A=p3_scene_wrf_pixels(D,lat,lon);
la=double(ncread(file,'XLAT'));lo=double(ncread(file,'XLONG'));ref=lo(1);
lo=ref+mod(lo-ref+180,360)-180;lon=ref+mod(lon-ref+180,360)-180;
raw=double(ncread(file,'QNRAIN'));v=nan(numel(lat),59);F=[];
try
    interp2(la,lo,zeros(size(la)),lat,lon,'linear');
catch
    F=scatteredInterpolant(la(:),lo(:),zeros(numel(la),1),'linear','none');
end
for k=1:59
    layer=raw(:,:,k);
    if isempty(F),z=interp2(la,lo,layer,lat,lon,'linear');
    else,F.Values=layer(:);z=F(lat,lon);end
    v(:,k)=z(:);
end
assert(all(isfinite(v(:)))&&all(v(:)>=0),'P3:RainNumber','Invalid sampled QNRAIN; no filling');
% Use the unchanged RT mass conversion, not a replacement thermodynamic density.
% Zero vapor conversion is allowed: both rain mass and number then remain zero.
rho=reshape(A.ap{4},numel(lat),59)./reshape(A.ap{5},numel(lat),59)/1000;
assert(all(isfinite(rho(:)))&&all(rho(:)>=0),'P3:RainDensity','Invalid vapor-based rain conversion');
vol=v.*rho;nr=cell(size(tasks));mass_error=0;rain_layers=0;cloud_layers=0;
for i=1:numel(tasks)
    nr{i}=[0;vol(i,1);.5*(vol(i,1:end-1)+vol(i,2:end))'];
    wr=reshape(A.ap{8}(i,1,:),59,1).*rho(i,:)'*1000;
    wr=WRFdata_quality_control(reshape(wr,1,1,59));wr=wr(:);
    wr=[0;wr(1);.5*(wr(1:end-1)+wr(2:end))];
    target=tasks{i}.atm(:,6);
    mass_error=max(mass_error,max(abs(wr-target)./max(1e-20,abs(target))));
    assert(all(nr{i}(target>0)>0),'P3:RainNumber','Positive rain has no sampled number');
    rain_layers=rain_layers+nnz(target>0);cloud_layers=cloud_layers+nnz(tasks{i}.atm(:,5)>0);
end
assert(mass_error<=1e-10,'P3:RainMapping','Rain mass/layer mapping differs from frozen input');
report=struct('file',file,'variable','QNRAIN','units',strtrim(u),'dimensions',[info.Dimensions.Length], ...
    'source_version',ncreadatt(file,'/','TITLE'),'mp_physics',ncreadatt(file,'/','MP_PHYSICS'), ...
    'column_count',numel(tasks),'sample_number_per_kg_range',[min(v(:)) max(v(:))], ...
    'rain_positive_layers',rain_layers,'cloud_positive_layers',cloud_layers,'mass_mapping_relative_error',mass_error, ...
    'zero_effective_density_layers',nnz(rho==0), ...
    'number_mapping','horizontal interpolation per kg; multiply by same dry-air density as RT liquid mass; adjacent levels averaged identically', ...
    'subgrid_fraction','grid mean as in baseline; no inferred in-cloud fraction', ...
    'source_rule','Official WRF v4.5 P3 mu_r=0; lambda limits 500..100000 m^-1; local modified WRF build not independently available');
assert(report.mp_physics==50&&contains(report.source_version,'V4.5'));
end
