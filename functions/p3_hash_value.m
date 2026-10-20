function h=p3_hash_value(value)
% Full content digest for deterministic cache identities (not timestamps).
md=java.security.MessageDigest.getInstance('MD5');
md.update(getByteStreamFromArray(value));
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
