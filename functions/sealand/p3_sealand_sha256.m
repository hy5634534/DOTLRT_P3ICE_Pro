function value=p3_sealand_sha256(file)
% Stream asset identities without loading an atlas into MATLAB memory.
md=java.security.MessageDigest.getInstance('SHA-256');
in=java.io.FileInputStream(java.io.File(file));
stream=java.security.DigestInputStream(in,md);guard=onCleanup(@()stream.close());
buffer=zeros(1,1048576,'int8');
while stream.read(buffer,0,numel(buffer))~=-1,end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
