function O=p3_sealand_observation(file,range)
% Preserve the original decoder, correcting the epoch only in this new entry.
O=p3_scene_observation(file,range);
for g=1:2,O.times{g}=O.times{g}+.5;end
% Validate the complete orbit rather than incorrectly comparing a subset to headers.
for g=1:2
    base=sprintf('/S%d/Data/',g);
    day=double(h5read(file,[base 'Scan_Daycnt']));ms=double(h5read(file,[base 'Scan_Mscnt']));
    scale=double(h5readatt(file,[base 'Scan_Mscnt'],'Slope'));offset=double(h5readatt(file,[base 'Scan_Mscnt'],'Intercept'));
    assert(numel(day)==numel(ms)&&all(isfinite(day(:)))&&all(day(:)>=0)&&all(day(:)==floor(day(:))) ...
        &&all(isfinite(ms(:)))&&all(ms(:)>=0),'SeaLand:ScanTime','Invalid complete scan counters');
    millis=ms(:)*scale+offset;
    assert(all(isfinite(millis))&&all(millis>=0&millis<86400000),'SeaLand:ScanTime','Calibrated milliseconds outside one day');
    t=datenum(2000,1,1,12,0,0)+day(:)+millis/86400000;
    assert(all(diff(t)>=0),'SeaLand:ScanTime','Nonmonotonic complete orbit times');
    a=stamp(file,'Observing Beginning Date','Observing Beginning Time');
    b=stamp(file,'Observing Ending Date','Observing Ending Time');
    assert(abs(t(1)-a)*86400<=5&&abs(t(end)-b)*86400<=5, ...
        'SeaLand:ScanTime','S%d global time endpoints disagree by more than five seconds',g);
end
end

function t=stamp(file,date_attr,time_attr)
d=char(h5readatt(file,'/',date_attr));h=char(h5readatt(file,'/',time_attr));
d=d(d~=char(0));h=h(h~=char(0)); % Fixed-length HDF attributes contain a terminating NUL.
t=datenum([strtrim(d) ' ' strtrim(h)],'yyyy-mm-dd HH:MM:SS.FFF');
end
