function test_file_md5_inprocess()
% Check the RT cellfun hash pattern with the MATLAB shell entry disabled.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
root=tempname;mkdir(root);shadow=fullfile(root,'shadow');mkdir(shadow);
guard=onCleanup(@()cleanup_test(root,shadow)); %#ok<NASGU>
fid=fopen(fullfile(shadow,'system.m'),'wt');
fprintf(fid,'function varargout=system(varargin)\nerror(''P3:ForbiddenShell'',''Shell disabled in hash regression'');\nend\n');fclose(fid);
addpath(shadow,'-begin');
names={'empty','quote'' space $literal','binary chunks'};
data={uint8([]),uint8('abc'),repmat(uint8(0:255),1,4097)};
expected={'d41d8cd98f00b204e9800998ecf8427e','900150983cd24fb0d6963f7d28e17f72', ...
    '3e2e51f419bcd80d9de0290be2de85ed'};
for k=1:numel(names)
    fid=fopen(fullfile(root,names{k}),'wb');fwrite(fid,data{k},'uint8');fclose(fid);
end
hashes=cellfun(@(n)p3_file_md5_inprocess(fullfile(root,n)),names,'UniformOutput',false);
assert(isequal(hashes,expected));
public_hashes=cellfun(@(n)p3_file_md5(fullfile(root,n)),names,'UniformOutput',false);
assert(isequal(public_hashes,expected));
for k=1:numel(names)
    file=fullfile(root,names{k});fid=fopen(file,'rb');actual=fread(fid,Inf,'*uint8');fclose(fid);
    assert(isequal(actual(:),data{k}(:))&&~isfile([file '.md5']));
end
missing=fullfile(root,'missing');rejected=false;
try,p3_file_md5_inprocess(missing);catch ME,rejected=strcmp(ME.identifier,'P3:MissingAsset');end
assert(rejected);
rejected=false;
try,p3_file_md5(missing);catch ME,rejected=strcmp(ME.identifier,'P3:MissingAsset');end
assert(rejected);
fprintf('FILE_MD5_INPROCESS_PASS: public and internal APIs, 3 known hashes and RT cellfun pattern, shell disabled, source bytes unchanged, no sidecars, missing source rejected\n');
end

function cleanup_test(root,shadow)
if any(strcmp(strsplit(path,pathsep),shadow)),rmpath(shadow);end
if isfolder(root),rmdir(root,'s');end
end
