function h=p3_write_md5_sidecar(filename)
% Stream MD5 inside MATLAB; no shell process or MATLAB system/bang channel.
% Preserve the input and refuse replacement of an existing checksum file.
assert(isfile(filename),'P3:MissingAsset','Missing asset: %s',filename);
sidecar=[filename '.md5'];
assert(~isfile(sidecar)&&~isfolder(sidecar),'P3:ExistingChecksum','Preserve existing checksum: %s',sidecar);
md=java.security.MessageDigest.getInstance('MD5');
try
    input=java.security.DigestInputStream(java.io.FileInputStream(filename),md);
    input_guard=onCleanup(@()input.close());
    buffer=zeros(1,1024*1024,'int8');
    % DigestInputStream updates the Java digest itself, independent of how
    % MATLAB copies Java byte-array arguments. Java read returns -1 at EOF.
    while input.read(buffer)~=-1,end
    clear input_guard;
catch ME
    error('P3:HashReadFailed','Cannot read %s: %s',filename,ME.message);
end
digest=typecast(md.digest(),'uint8');
h=lower(reshape(dec2hex(digest,2).',1,[]));
folder=fileparts(filename);if isempty(folder),folder=pwd;end
tmp=[tempname(folder) '.md5'];
tmp_guard=onCleanup(@()remove_tmp(tmp)); %#ok<NASGU>
[out,msg]=fopen(tmp,'wb');
assert(out>=0,'P3:ChecksumWriteFailed','Cannot open checksum temporary file: %s',msg);
payload=unicode2native(sprintf('%s  %s\n',h,filename),'UTF-8');
try
    written=fwrite(out,payload,'uint8');
    [msg,err]=ferror(out);
catch ME
    fclose(out);rethrow(ME);
end
closed=fclose(out);
assert(written==numel(payload)&&err==0&&closed==0,'P3:ChecksumWriteFailed', ...
    'Cannot write checksum for %s: %s',filename,msg);
assert(~isfile(sidecar)&&~isfolder(sidecar),'P3:ExistingChecksum','Preserve existing checksum: %s',sidecar);
[ok,msg]=movefile(tmp,sidecar);
assert(ok,'P3:ChecksumWriteFailed','Cannot publish checksum for %s: %s',filename,msg);
end

function remove_tmp(filename)
if isfile(filename),delete(filename);end
end
