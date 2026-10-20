function s=p3_scene_salinity(D,lat,lon)
% Default global SSS follows the original spherical salinity_calc exactly:
% inclusive -180..180/-90..90 grid, interp2 spline, negative values -> zero.
if isempty(D.salinity_file)
    assert(~isempty(D.sea_salinity),'P3:SalinityInput','Supply sea_salinity.mat (Lat, Long, salinity) or explicitly set sea_salinity');
    s=repmat(double(D.sea_salinity),size(lat));
else
    vars=whos('-file',D.salinity_file);
    if any(strcmp({vars.name},'SSS'))
        q=load(D.salinity_file,'SSS');assert(isnumeric(q.SSS)&&ismatrix(q.SSS),'P3:SalinityInput','Expected a 2-D SSS field');
        [x,y]=meshgrid(linspace(-180,180,size(q.SSS,2)),linspace(-90,90,size(q.SSS,1)));
        query=double(lon);wrap=query<-180|query>180;query(wrap)=mod(query(wrap)+180,360)-180;
        s=interp2(x,y,q.SSS,query,double(lat),'spline');
        s(s<0)=0; % Preserve the original spherical preprocessing, including its coast treatment.
        s(~isfinite(lat)|lat<-90|lat>90|~isfinite(lon))=NaN;
        return;
    end
    q=load(D.salinity_file,'Lat','Long','salinity');
    assert(isfield(q,'salinity'),'P3:SalinityInput','Salinity MAT must contain salinity');
    if isscalar(q.salinity),s=repmat(double(q.salinity),size(lat));
    else
        assert(isfield(q,'Lat')&&isfield(q,'Long')&&isequal(size(q.Lat),size(q.Long),size(q.salinity)), ...
            'P3:SalinityInput','Salinity grid requires equal-sized Lat, Long, salinity');
        good=isfinite(q.Lat)&isfinite(q.Long)&isfinite(q.salinity);
        assert(nnz(good)>=3,'P3:SalinityInput','Insufficient valid salinity grid points');
        x=double(q.Long(good));ref=x(1);x=ref+mod(x-ref+180,360)-180;
        F=scatteredInterpolant(x,double(q.Lat(good)),double(q.salinity(good)),'linear','none');
        s=F(ref+mod(double(lon)-ref+180,360)-180,double(lat));
    end
end
assert(all(s(isfinite(s))>=0&s(isfinite(s))<=50),'P3:SalinityInput','Salinity outside 0..50 PSU');
end
