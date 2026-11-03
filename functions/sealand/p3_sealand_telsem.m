function varargout=p3_sealand_telsem(action,root,queries)
% Batch queries: month, latitude, longitude, frequency GHz, zenith deg.
record=jsondecode(fileread(fullfile(root,'manifest.json')));
if strcmp(action,'identity')
    needed={'telsem_batch_v1','correlations','telsem2/mod_mwatlas_m2.F90'};
    verify(root,record,needed);
    varargout={struct('model','TELSEM2','manifest_sha256',p3_sealand_sha256(fullfile(root,'manifest.json')), ...
        'native_resolution_deg',.25,'temperature','WRF_TSK','boundary','polarized_specular', ...
        'snow_response','monthly_climatology_only','angle_note',record.angular_documentation)};return;
end
assert(strcmp(action,'query'),'SeaLand:AtlasAction','Unknown TELSEM2 action');
assert(isnumeric(queries)&&size(queries,2)==5,'SeaLand:AtlasQuery','Expected month/lat/lon/frequency/angle rows');
if isempty(queries),varargout={zeros(0,2),zeros(0,1)};return;end
needed={'telsem_batch_v1','correlations'};
months=unique(queries(:,1));
for m=months(:)',needed{end+1}=sprintf('ssmi_mean_emis_climato_%02d_cov_interpol_M2',m);end
verify(root,record,needed);
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
folder=tempname(fullfile(pdir,'scratch'));mkdir(folder);guard=onCleanup(@()rmdir(folder,'s'));
qfile=fullfile(folder,'query.txt');ofile=fullfile(folder,'result.txt');
% Month sorting keeps atlas reads bounded to the requested months.
[~,order]=sort(queries(:,1));q=queries(order,:);
fid=fopen(qfile,'w');assert(fid>=0);fprintf(fid,'%d\n',size(q,1));fprintf(fid,'%.0f %.17g %.17g %.17g %.17g\n',q.');fclose(fid);
exe=fullfile(root,'telsem_batch_v1');
command=sprintf('%s %s %s %s > %s 2>&1',quote(exe),quote(root),quote(qfile),quote(ofile),quote(fullfile(folder,'tool.log')));
[code,~]=system(command);
assert(code==0,'SeaLand:AtlasProcess','TELSEM2 batch failed (%d): %s',code,fileread(fullfile(folder,'tool.log')));
fid=fopen(ofile,'r');assert(fid>=0);n=fscanf(fid,'%d',1);a=fscanf(fid,'%f',[3 Inf]).';fclose(fid);
assert(n==size(q,1)&&isequal(size(a),[n 3]),'SeaLand:AtlasOutput','Incomplete TELSEM2 batch output');
back=zeros(size(a));back(order,:)=a;
varargout={back(:,2:3),back(:,1)};
end

function verify(root,record,names)
for k=1:numel(names)
    i=find(strcmp({record.files.path},names{k}),1);
    assert(~isempty(i),'SeaLand:AtlasManifest','Missing asset record: %s',names{k});
    file=fullfile(root,names{k});
    assert(isfile(file)&&strcmp(p3_sealand_sha256(file),record.files(i).sha256), ...
        'SeaLand:AtlasIdentity','TELSEM2 asset changed: %s',names{k});
end
end

function out=quote(value)
% POSIX quoting for project paths; no command interpolation from observations.
assert(~contains(value,char(0))&&~contains(value,newline),'SeaLand:Path','Invalid path');
out=['''' strrep(value,'''','''"''"''') ''''];
end
