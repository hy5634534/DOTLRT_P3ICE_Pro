function folder=generic_scene_fixture(base,scene,nz,nf)
% Small, reproducible P3/HDF input fixture; no existing scene is copied/changed.
if nargin<3,nz=59;end
folder=fullfile(base,'synthetic',scene);mkdir(folder);
if nargin<4,nf=4;end
file=fullfile(folder,'FY3G_fixture.HDF');nl=6;
[fv,li]=ndgrid(1:nf,1:nl);la=31+.05*fv+.01*li;lo=121+.05*fv+.01*li;
for g=1:2
    prefix=sprintf('/S%d',g);
    if g==1,band='EARTH_OBSERVE_BT_10_to_89GHz';else,band='EARTH_OBSERVE_BT_50_to_183GHz';end
    path=[prefix '/Data/' band];raw=int16(-8000*ones(10+6*(g==2),nf,nl));
    put(path,raw);h5writeatt(file,path,'Slope',single(.01));h5writeatt(file,path,'Intercept',single(327.68));
    put([prefix '/Geolocation/Latitude'],single(la+.02*(g-1)));
    put([prefix '/Geolocation/Longitude'],single(lo+.02*(g-1)));
    put([prefix '/Geolocation/Sensor_Zenith'],int16(5000*ones(nf,nl)));
    put([prefix '/QA/QA_Scan_Flag'],int16(zeros(nl,1)));
    day=round(datenum(scene(1:8),'yyyymmdd')-datenum(2000,1,1));
    put([prefix '/Data/Scan_Daycnt'],int32(day*ones(nl,1)));
    path=[prefix '/Data/Scan_Mscnt'];put(path,int32(432000000+(1:nl)'*10000+500*(g-1)));
    h5writeatt(file,path,'Slope',single(.1));h5writeatt(file,path,'Intercept',single(0));
end
put('/S1/Data/SatFlag',uint8(20*ones(nl,1)));
wrf=fullfile(folder,'wrfout_fixture');[lat,lon]=meshgrid(30:33,120:124);nx=5;ny=4;
lev=reshape((1:nz)-.5,1,1,nz);height=repmat(lev*300,nx,ny,1);
pres=100000*exp(-height/8000);tk=288-height*.006;
qi=zeros(nx,ny,nz);qi(:,:,min(20,nz):min(30,nz))=1e-5;
massdims={'west_east',nx,'south_north',ny,'bottom_top',nz,'Time',1};
surface={'west_east',nx,'south_north',ny,'Time',1};
write('XLAT',lat,surface);write('XLONG',lon,surface);
write('P',zeros(size(pres)),massdims);write('PB',pres,massdims);
write('T',tk./(pres/100000).^(287/1004.5)-300,massdims);
write('QVAPOR',.002*ones(size(pres)),massdims);
for name={'QCLOUD','QRAIN'},write(name{1},zeros(size(pres)),massdims);end
write('QICE',qi,massdims);write('QNICE',1e4*ones(size(pres)),massdims);
write('QIR',.2*qi,massdims);write('QIB',.2*qi/400,massdims);
stagger={'west_east',nx,'south_north',ny,'bottom_top_stag',nz+1,'Time',1};
z=repmat(reshape(0:nz,1,1,nz+1)*300,nx,ny,1);
write('PH',z*9.81,stagger);write('PHB',zeros(size(z)),stagger);
for pair={{'TSK',290},{'U10',5},{'V10',2},{'LANDMASK',0}}
    x=pair{1};write(x{1},x{2}*ones(nx,ny),surface);
end
stamp=[datestr(datenum(scene(1:8),'yyyymmdd'),'yyyy-mm-dd') '_12:00:00'];
nccreate(wrf,'Times','Dimensions',{'DateStrLen',19,'Time',1},'Datatype','char');ncwrite(wrf,'Times',stamp(:));

    function put(path,value)
        h5create(file,path,size(value),'Datatype',class(value));h5write(file,path,value);
    end
    function write(name,value,dimensions)
        nccreate(wrf,name,'Dimensions',dimensions,'Datatype','double');ncwrite(wrf,name,value);
    end
end
