function report=audit_liquid_scene_number()
% Check missing rain number on actual scene coordinates before any long run.
pdir=fileparts(fileparts(mfilename('fullpath')));folder=fullfile(fileparts(pdir),'data','snow_sea','20240113_1844_1150to1250');
w=fullfile(folder,'wrfout_d01_3km_P3_2024-01-13_18:30:00');h=dir(fullfile(folder,'FY3G*.HDF'));assert(numel(h)==1);h=fullfile(h.folder,h.name);
lat=[];lon=[];
for g=1:2
    a=double(h5read(h,sprintf('/S%d/Geolocation/Latitude',g)));b=double(h5read(h,sprintf('/S%d/Geolocation/Longitude',g)));
    a=a(:,1151:1250);b=b(:,1151:1250);lat=[lat;a(:)];lon=[lon;b(:)]; %#ok<AGROW>
end
x=double(ncread(w,'XLAT'));y=double(ncread(w,'XLONG'));F=[];
try
    interp2(x,y,zeros(size(x)),lat,lon,'linear');
catch
    F=scatteredInterpolant(x(:),y(:),zeros(numel(x),1),'linear','none');
end
nr=double(ncread(w,'QNRAIN'));qr=double(ncread(w,'QRAIN'));N=nan(numel(lat),59);Q=N;
for k=1:59
    for kind=1:2
        if kind==1,a=nr(:,:,k);else,a=qr(:,:,k);end
        if isempty(F),v=interp2(x,y,a,lat,lon,'linear');else,F.Values=a(:);v=F(lat,lon);end
        if kind==1,N(:,k)=v;else,Q(:,k)=v;end
    end
end
N=[N(:,1) .5*(N(:,1:end-1)+N(:,2:end))];Q=[Q(:,1) .5*(Q(:,1:end-1)+Q(:,2:end))];
bad=isfinite(Q)&Q>0&N<=0;
report=struct('missing_number_layers',nnz(bad),'affected_geometry_columns',nnz(any(bad,2)), ...
    'maximum_bad_qrain_kgkg',max([0;Q(bad)]),'positive_layers',nnz(Q>0),'full_RT',false);
file=fullfile(pdir,'logs','liquid_scene_number_audit_20261106.json');fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('LIQUID_FULL_NUMBER_AUDIT missing_number_layers=%d columns=%d max_qrain=%.12g\n', ...
    report.missing_number_layers,report.affected_geometry_columns,report.maximum_bad_qrain_kgkg);
end
