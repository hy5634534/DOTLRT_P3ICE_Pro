function h=p3_file_md5_inprocess(filename)
% Read-only MD5 using Java's digest stream; no external commands or sidecar.
assert(isfile(filename),'P3:MissingAsset','Missing asset: %s',filename);
md=java.security.MessageDigest.getInstance('MD5');
try
    input=java.security.DigestInputStream(java.io.FileInputStream(filename),md);
    input_guard=onCleanup(@()input.close());
    buffer=zeros(1,1024*1024,'int8');
    while input.read(buffer)~=-1,end
    clear input_guard;
catch ME
    error('P3:HashReadFailed','Cannot read %s: %s',filename,ME.message);
end
digest=typecast(md.digest(),'uint8');
h=lower(reshape(dec2hex(digest,2).',1,[]));
end
