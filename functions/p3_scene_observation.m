function O=p3_scene_observation(file,range)
% Read actual scan times and flags; never synthesize times from scene names.
O=struct();O.times=cell(1,2);O.satflags=cell(1,2);
bands={'EARTH_OBSERVE_BT_10_to_89GHz','EARTH_OBSERVE_BT_50_to_183GHz'};
for g=1:2
    group=sprintf('/S%d',g);path=[group '/Data/' bands{g}];
    info=h5info(file,path);sz=info.Dataspace.Size;
    assert(numel(sz)==3&&sz(1)==10+6*(g==2)&&range(2)<=sz(3), ...
        'P3:ObservationShape','Invalid channel count or out-of-range scan interval for S%d',g);
    assert(abs(double(h5readatt(file,path,'Slope'))-.01)<1e-7&& ...
        abs(double(h5readatt(file,path,'Intercept'))-327.68)<1e-4, ...
        'P3:Calibration','Unsupported MWRI calibration attributes');
    day=double(h5read(file,[group '/Data/Scan_Daycnt']));day=day(:);
    ms=double(h5read(file,[group '/Data/Scan_Mscnt']));ms=ms(:);
    assert(numel(day)>=range(2)&&numel(ms)>=range(2),'P3:ScanTime','Incomplete scan times');
    di=range(1):range(2);day=day(di);ms=ms(di);
    assert(all(isfinite(day)&day>=0&isfinite(ms)&ms>=0&ms<=8.64e8),'P3:ScanTime','Invalid scan day/millisecond values');
    scale=double(h5readatt(file,[group '/Data/Scan_Mscnt'],'Slope'));
    offset=double(h5readatt(file,[group '/Data/Scan_Mscnt'],'Intercept'));
    O.times{g}=datenum(2000,1,1)+day+(ms*scale+offset)/86400000;
    assert(all(diff(O.times{g})>=0),'P3:ScanTime','Scan times are not monotonic');
end
% S2 L1 has no SatFlag dataset; spacecraft manoeuvre flags are common (S1).
sat=double(h5read(file,'/S1/Data/SatFlag'));sat=sat(:);
assert(numel(sat)>=range(2),'P3:ScanFlag','Incomplete satellite flags');
O.satflags={sat(range(1):range(2)),sat(range(1):range(2))};
end
