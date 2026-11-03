function report=test_sealand_contract()
% Small boundary cases, with no RT or changes to real observations.
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','sealand'));
folder=tempname(fullfile(pdir,'scratch'));mkdir(folder);guard=onCleanup(@()rmdir(folder,'s'));
file=fullfile(folder,'time.h5');t=datenum(2024,1,31,23,59,59)+(0:2)'/86400;
epoch=datenum(2000,1,1,12,0,0);day=floor(t-epoch);ms=round((t-epoch-day)*86400000);
bands={'EARTH_OBSERVE_BT_10_to_89GHz','EARTH_OBSERVE_BT_50_to_183GHz'};
for g=1:2
    base=sprintf('/S%d/Data/',g);band=[base bands{g}];
    h5create(file,band,[10+6*(g==2) 2 3],'Datatype','int16');
    h5writeatt(file,band,'Slope',.01);h5writeatt(file,band,'Intercept',327.68);
    h5create(file,[base 'Scan_Daycnt'],[3 1]);h5write(file,[base 'Scan_Daycnt'],day);
    h5create(file,[base 'Scan_Mscnt'],[3 1]);h5write(file,[base 'Scan_Mscnt'],ms);
    h5writeatt(file,[base 'Scan_Mscnt'],'Slope',1);h5writeatt(file,[base 'Scan_Mscnt'],'Intercept',0);
end
h5create(file,'/S1/Data/SatFlag',[3 1]);
h5writeatt(file,'/','Observing Beginning Date','2024-01-31');
h5writeatt(file,'/','Observing Beginning Time','23:59:59.000');
h5writeatt(file,'/','Observing Ending Date','2024-02-01');
h5writeatt(file,'/','Observing Ending Time','00:00:01.000');
O=p3_sealand_observation(file,[1 3]);assert(max(abs(O.times{1}-t))*86400<1e-4);
O=p3_sealand_observation(file,[3 3]);assert(numel(O.times{1})==1);
expect(@()p3_sealand_observation(file,[1 4]),'P3:ObservationShape');
h5writeatt(file,'/','Observing Ending Time','00:00:07.000');
expect(@()p3_sealand_observation(file,[1 1]),'SeaLand:ScanTime');
h5writeatt(file,'/','Observing Ending Time','00:00:01.000');
h5write(file,'/S2/Data/Scan_Mscnt',ms([2 1 3]));
expect(@()p3_sealand_observation(file,[1 3]),'P3:ScanTime');
h5write(file,'/S2/Data/Scan_Mscnt',ms);
h5write(file,'/S2/Data/Scan_Daycnt',day+[0;.5;0]);
expect(@()p3_sealand_observation(file,[1 1]),'SeaLand:ScanTime');
% Month-specific, V/H-ordered tables and missing exact cells.
Q=struct('type',uint8([2;2;2]),'valid',true(3,1),'reason',{{'';'';''}}, ...
    'height_m',zeros(3,1),'coastal',false(3,1),'snow_present',false(3,1));
lat=[40 40;0 0];lon=[-100 -100;-140 -140];pixels=[1 1;1 2;2 1];freq=[18.7 164.75 166.25];
root=fullfile(pdir,'data','telsem2_v1');
B=p3_sealand_prepare(Q,lat,lon,t([1 3]),pixels,freq,root,true);
assert(isequal(B.months,[1;2;1])&&all(B.Q.valid(1:2))&&~B.Q.valid(3));
assert(strcmp(B.Q.reason{3},'atlas_cell_missing'));
s=p3_sealand_pixel(B,1,2,freq);assert(s.month==2&&s.angle_extension);
[e,status]=p3_sealand_telsem('query',root,[2 40 -100 18.7 50]);assert(status==0);
assert(isequal(s.table(6,2:3,1),1-e)&&isequal(s.table(:,1,1),(0:10:80)'));
expect(@()p3_sealand_prepare(Q,lat,lon,t([1 3]),pixels,freq,root,false),'SeaLand:AnglePolicy');
report=struct('passed',true,'noon_epoch',true,'UTC_month_boundary',true,'endpoint_check_on_single_row',true, ...
    'invalid_counters_rejected',true,'monthly_VH_sideband_tables',true,'missing_atlas_invalid',true);
fid=fopen(fullfile(pdir,'logs','sealand_20261103','contract_unit.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEALAND_CONTRACT_PASS noon_epoch, month_boundary, endpoints, VH, missing_atlas\n');
end

function expect(fn,id)
try,fn();catch ex,assert(strcmp(ex.identifier,id),'Unexpected error: %s',ex.identifier);return;end
error('Expected rejection: %s',id);
end
