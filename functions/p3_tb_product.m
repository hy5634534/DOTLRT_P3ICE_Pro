function result=p3_tb_product(action,file,varargin)
% A self-contained final MAT. No index, checksum sidecar or scene workspace.
if strcmp(action,'reuse')
    result=false;if ~isfile(file),return;end
    q=load(file);validate(q,varargin{1});result=true;return;
end
assert(strcmp(action,'write'),'P3:ProductAction','Unknown product action');
q=varargin{1};mode=varargin{2};assert(ismember(mode,{'continue','overwrite'}));
assert(~isfile(file)||strcmp(mode,'overwrite'),'P3:ProductExists','Preserve existing result: %s',file);
q.meta_out.payload_md5=digest(q);validate(q,q.meta_out.run_identity);
folder=fileparts(file);if ~isfolder(folder),mkdir(folder);end
tmp=[tempname(folder) '.mat'];guard=onCleanup(@()remove_tmp(tmp)); %#ok<NASGU>
save(tmp,'-struct','q','-v7.3');
check=load(tmp);validate(check,q.meta_out.run_identity);clear check;
assert(~isfile(file)||strcmp(mode,'overwrite'),'P3:ProductExists','Another result appeared; preserved: %s',file);
[ok,msg]=movefile(tmp,file,'f');assert(ok,'P3:ProductSave','%s',msg);
result=q.meta_out;
end

function validate(q,identity)
required={'TbMap','TbMap_raw','valid_mask','valid_mask_raw','meta_out','freeze'};
assert(all(isfield(q,required)),'P3:ProductFormat','Existing file is not a self-contained result; preserved. Use a new destination or explicit overwrite to recalculate.');
m=q.meta_out;
assert(isfield(m,'storage_layout')&&strcmp(m.storage_layout,'single_mat_memory_v1') ...
    &&strcmp(m.run_identity,identity),'P3:ProductIdentity', ...
    'Existing result has a different identity/format; preserved. Use a new destination or explicit overwrite to recalculate.');
assert(m.nfail==0,'P3:ProductIncomplete','Do not publish/reuse a result with failed RT calls');
assert(isequal(size(q.TbMap),size(q.TbMap_raw),size(q.valid_mask),size(q.valid_mask_raw))&&size(q.TbMap,3)==26);
validateattributes(m.channels,{'numeric'},{'vector','integer','>=',1,'<=',26});
assert(numel(unique(m.channels))==numel(m.channels));
for ch=m.channels(:)'
    a=q.TbMap(:,:,ch);v=logical(q.valid_mask(:,:,ch));b=q.TbMap_raw(:,:,ch);w=logical(q.valid_mask_raw(:,:,ch));
    assert(all(isfinite(a(v)))&&all(isfinite(b(w))),'P3:ProductIncomplete','Nonfinite valid TB');
end
assert(strcmp(q.freeze.run_identity,identity)&&isequaln(q.freeze.habit_mapping,m.habit_mapping));
assert(isfield(m,'payload_md5')&&strcmp(m.payload_md5,digest(q)),'P3:ProductChecksum','Final MAT payload changed; preserved');
end

function hash=digest(q)
data=orderfields(rmfield(q,'meta_out'));
if isfield(data.freeze,'sel')&&istable(data.freeze.sel),data.freeze.sel=table2struct(data.freeze.sel);end
% Keep the historical byte stream/hash, but bound each MATLAB-to-Java transfer.
bytes=getByteStreamFromArray(data);
md=java.security.MessageDigest.getInstance('MD5');chunk=8*1024*1024;
for first=1:chunk:numel(bytes)
    md.update(bytes(first:min(first+chunk-1,numel(bytes))));
end
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

function remove_tmp(file)
if isfile(file),delete(file);end
end
