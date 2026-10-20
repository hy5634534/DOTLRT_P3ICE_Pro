function test_write_md5_sidecar()
% Known vectors, streaming boundary, shell failure isolation, immutable output.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
root=tempname;mkdir(root);
% Shadow system with a deliberate error: this regression must never call it.
shadow=fullfile(root,'shadow');mkdir(shadow);
guard=onCleanup(@()cleanup_test(root,shadow)); %#ok<NASGU>
f=fopen(fullfile(shadow,'system.m'),'wt');
fprintf(f,'function varargout=system(varargin)\nerror(''P3:ForbiddenShell'',''Shell disabled in checksum regression'');\nend\n');fclose(f);
addpath(shadow,'-begin');
names={'empty file','quote'' space $literal','binary chunks'};
data={uint8([]),uint8('abc'),repmat(uint8(0:255),1,4097)};
expected={'d41d8cd98f00b204e9800998ecf8427e','900150983cd24fb0d6963f7d28e17f72','3e2e51f419bcd80d9de0290be2de85ed'};
for k=1:numel(names)
    file=fullfile(root,names{k});fid=fopen(file,'wb');fwrite(fid,data{k},'uint8');fclose(fid);
    h=p3_write_md5_sidecar(file);assert(strcmp(h,expected{k}));
    content=fileread([file '.md5']);assert(strcmp(content,sprintf('%s  %s\n',h,file)));
    fid=fopen(file,'rb');actual=fread(fid,Inf,'*uint8');fclose(fid);
    assert(isequal(actual(:),data{k}(:)),'Input was modified');
    rejected=false;
    try,p3_write_md5_sidecar(file);catch ME,rejected=strcmp(ME.identifier,'P3:ExistingChecksum');end
    assert(rejected&&strcmp(fileread([file '.md5']),content));
end

missing=fullfile(root,'missing');rejected=false;
try,p3_write_md5_sidecar(missing);catch ME,rejected=strcmp(ME.identifier,'P3:MissingAsset');end
assert(rejected&&~isfile([missing '.md5']));
% A directory cannot be published as the checksum destination.
file=fullfile(root,'blocked');fid=fopen(file,'wb');fwrite(fid,'abc');fclose(fid);
mkdir([file '.md5']);
rejected=false;
try,p3_write_md5_sidecar(file);catch ME,rejected=strcmp(ME.identifier,'P3:ExistingChecksum');end
assert(rejected&&isfolder([file '.md5']));
% Successful checks must leave no temporary .md5 files at the root.
assert(numel(dir(fullfile(root,'*.md5')))==4);
fprintf('WRITE_MD5_SIDECAR_PASS: 3 known vectors (0/3/1048832 bytes), shell disabled, source unchanged, existing checksum/file-directory and missing source rejected\n');
end

function cleanup_test(root,shadow)
if any(strcmp(strsplit(path,pathsep),shadow)),rmpath(shadow);end
if isfolder(root),rmdir(root,'s');end
end
