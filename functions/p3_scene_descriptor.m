function D=p3_scene_descriptor(pdir,dataset,scene,opts)
% Resolve one compatible FY3G/P3 scene. Scan convention is (first,last].
assert(ischar(scene)&&~isempty(regexp(scene,'^\d{8}_\d{4}_\d+to\d+$','once')), ...
    'P3:SceneName','Expected YYYYMMDD_HHMM_firsttolast');
assert(ischar(dataset)&&~isempty(regexp(dataset,'^[A-Za-z0-9_-]+$','once')),'P3:Dataset','Unsafe dataset name');
t=regexp(scene,'^(\d{8}_\d{4})_(\d+)to(\d+)$','tokens','once');
first=str2double(t{2});last=str2double(t{3});
assert(first>=0&&last>first,'P3:ScanRange','Scan interval must have last > first >= 0');
D=struct('scene',scene,'slc',[t{2} 'to' t{3}],'range',[first+1 last], ...
    'folder',fullfile(opts.scene_root,dataset,scene));
assert(isfolder(D.folder),'P3:SceneDirectory','Missing scene directory: %s',D.folder);
D.hdf=choose(D.folder,opts.mwri_filename,'FY3G*.HDF','HDF');
wrf_folder=D.folder;
if isfield(opts,'wrf_root')&&~isempty(opts.wrf_root)
    wrf_folder=fullfile(opts.wrf_root,scene);
end
D.wrf=choose(wrf_folder,opts.wrf_filename,'wrfout*','WRF');
info=ncinfo(D.wrf);names={info.Variables.Name};
required={'XLAT','XLONG','P','PB','PH','PHB','T','QVAPOR','QCLOUD','QRAIN','QICE', ...
    'QNICE','QIR','QIB','TSK','U10','V10','LANDMASK','Times'};
missing=setdiff(required,names);
assert(isempty(missing),'P3:MissingP3Variables','WRF lacks required P3/input variables: %s',strjoin(missing,', '));
ni=ncinfo(D.wrf,'P');dims={ni.Dimensions.Name};lengths=[ni.Dimensions.Length];
assert(any(strcmp(dims,'bottom_top'))&&lengths(strcmp(dims,'bottom_top'))==59, ...
    'P3:VerticalLayers','Requires 59 WRF mass levels + surface = 60 DOTLRT levels');
if any(strcmp(dims,'Time'))
    assert(lengths(strcmp(dims,'Time'))==1,'P3:WRFTimes','Select a WRF file with exactly one time record');
end
tt=strtrim(char(ncread(D.wrf,'Times'))');
assert(size(tt,1)==1&&~isempty(regexp(tt,'^\d{4}-\d\d-\d\d_\d\d:\d\d:\d\d$','once')), ...
    'P3:WRFTimes','Invalid WRF Times');
D.wrf_time=datenum(strrep(tt,'_',' '),'yyyy-mm-dd HH:MM:SS');D.wrf_time_text=tt;
assert(ismember(opts.scene_input_mode,{'auto','generic'}),'P3:SceneInputMode','Use auto or generic');
default_root=fullfile(fileparts(pdir),'data');
D.legacy=strcmp(opts.scene_input_mode,'auto')&&strcmp(scene,'20240113_1844_1150to1250')&& ...
    strcmp(dataset,'snow_sea')&&isempty(opts.wrf_filename)&&isempty(opts.mwri_filename)&& ...
    isempty(opts.wrf_txt_dir)&&isempty(opts.salinity_file)&&isempty(opts.sea_salinity)&& ...
    strcmp(char(java.io.File(opts.scene_root).getCanonicalPath()),char(java.io.File(default_root).getCanonicalPath()));
D.thermo_files={};
folders={fullfile(D.folder,'wrf_txt'),D.folder};
if ~isempty(opts.wrf_txt_dir),folders={opts.wrf_txt_dir};end
if D.legacy,folders={fullfile(pdir,'data','wrf_txt')};end
for k=1:numel(folders)
    pair={fullfile(folders{k},['modelTemperature' tt '.txt']),fullfile(folders{k},['modelRHumidity' tt '.txt'])};
    assert(isfile(pair{1})==isfile(pair{2}),'P3:ThermoPair','Temperature/RHumidity TXT must be supplied as a pair');
    if all(cellfun(@isfile,pair)),D.thermo_files=pair;break;end
end
if ~isempty(opts.wrf_txt_dir)
    assert(~isempty(D.thermo_files),'P3:ThermoPair','No matching temperature/RH TXT in %s',opts.wrf_txt_dir);
end
D.salinity_file=opts.salinity_file;
if isempty(D.salinity_file)&&isfile(fullfile(D.folder,'sea_salinity.mat'))
    D.salinity_file=fullfile(D.folder,'sea_salinity.mat');
elseif ~isempty(D.salinity_file)&&~isfile(D.salinity_file)
    D.salinity_file=fullfile(D.folder,D.salinity_file);
end
assert(isempty(D.salinity_file)||isfile(D.salinity_file),'P3:SalinityInput','Missing salinity file');
D.sea_salinity=opts.sea_salinity;
if isempty(D.salinity_file)&&isempty(D.sea_salinity)
    D.salinity_file=fullfile(pdir,'data','SSS_global_0.5.mat');
    assert(isfile(D.salinity_file),'P3:SalinityInput','Missing original spherical global salinity asset: %s',D.salinity_file);
end
if ~D.legacy&&isempty(D.salinity_file)
    assert(~isempty(D.sea_salinity),'P3:SalinityInput', ...
        'Supply sea_salinity.mat (Lat, Long, salinity), or explicitly configure sea_salinity in PSU');
    validateattributes(D.sea_salinity,{'numeric'},{'scalar','real','finite','>=',0,'<=',50},mfilename,'sea_salinity');
end
D.assets=[{D.hdf,D.wrf},D.thermo_files];
if ~isempty(D.salinity_file),D.assets{end+1}=D.salinity_file;end
D.digests=cell(numel(D.assets),2);
for k=1:numel(D.assets),D.digests(k,:)={D.assets{k},p3_file_md5(D.assets{k})};end
D.identity=p3_hash_value(struct('schema',1,'files',{D.digests},'range',D.range, ...
    'salinity',D.sea_salinity,'legacy',D.legacy));
end

function file=choose(folder,configured,pattern,kind)
if isempty(configured)
    files=dir(fullfile(folder,pattern));files=files(~[files.isdir]);
    if strcmp(kind,'WRF')&&numel(files)>1
        compatible=false(size(files));
        for k=1:numel(files)
            try
                info=ncinfo(fullfile(files(k).folder,files(k).name));
                compatible(k)=all(ismember({'QNICE','QIR','QIB'},{info.Variables.Name}));
            catch
                compatible(k)=false;
            end
        end
        files=files(compatible);
    end
    assert(numel(files)==1,'P3:AmbiguousInput','Expected exactly one %s in %s; specify its filename explicitly',kind,folder);
    file=fullfile(files(1).folder,files(1).name);
else
    file=configured;if ~isfile(file),file=fullfile(folder,configured);end
    assert(isfile(file),'P3:MissingInput','Missing %s: %s',kind,file);
end
end
