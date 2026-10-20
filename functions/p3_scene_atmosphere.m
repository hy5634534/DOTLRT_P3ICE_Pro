function [S,file]=p3_scene_atmosphere(pdir,D,Lat,Long,pixels,dataset,cache_root)
% Build a versioned scene/subset S2 atmosphere; frozen assets stay untouched.
pixels=unique(pixels,'rows');assert(~isempty(pixels),'P3:ScenePixels','No S2 pixels requested');
sources={'p3_scene_atmosphere','p3_scene_wrf_pixels','p3_scene_salinity','DOTLRT_atmosphere_inputs','WRFdata_quality_control'};
hashes=cell(size(sources));for k=1:numel(sources),hashes{k}=p3_file_md5(which(sources{k}));end
identity=struct('schema',1,'scene',D.identity,'pixels',pixels,'shape',size(Lat),'code',{hashes});
key=p3_hash_value(identity);
if nargin<7,cache_root=fullfile(pdir,'data','scene_inputs',D.scene);end
memory_only=isempty(cache_root);file='';
if ~memory_only
file=fullfile(cache_root,[key '.mat']);
folder=fileparts(file);if ~isfolder(folder),mkdir(folder);end
handle=java.io.RandomAccessFile(fullfile(folder,[key '.lock']),'rw');channel=handle.getChannel();
try,lock=channel.tryLock();catch,channel.close();handle.close();error('P3:SceneInputBusy','Input cache is being prepared');end
if isempty(lock),channel.close();handle.close();error('P3:SceneInputBusy','Input cache is being prepared');end
guard=onCleanup(@()unlock(lock,channel,handle)); %#ok<NASGU>
if isfile(file)
    assert(isfile([file '.md5']),'P3:SceneInputCache','Missing input cache checksum');
    expected=regexp(fileread([file '.md5']),'^[a-f0-9]{32}','match','once');
    assert(strcmp(expected,p3_file_md5(file)),'P3:SceneInputCache','Input cache checksum mismatch');
    q=load(file,'S','identity');assert(isequaln(q.identity,identity),'P3:SceneInputCache','Scene cache identity mismatch');S=q.S;return;
end
end
ix=sub2ind(size(Lat),pixels(:,1),pixels(:,2));
A=p3_scene_wrf_pixels(D,Lat(ix),Long(ix));ap=A.ap;
atm=DOTLRT_atmosphere_inputs(D.scene,D.slc,ap{2},ap{4},ap{5},ap{6},ap{7}, ...
    ap{9},ap{10},ap{22},ap{8},ap{11},ap{1},ap{14},dataset,0);
nf=size(Lat,1);nl=size(Lat,2);atmi=nan(nf,nl,60,9);atmi2=reshape(atmi,nf*nl,60,9);
atmi2(ix,:,:)=reshape(atm,numel(ix),60,9);atmi=reshape(atmi2,nf,nl,60,9);
full=cell(1,22);
for k=[1 2 4:14 16 19 22]
    nz=size(ap{k},3);v=nan(nf*nl,nz);v(ix,:)=reshape(ap{k},numel(ix),nz);full{k}=reshape(v,nf,nl,nz);
end
full{20}=ap{20};outside=true(nf,nl);outside(ix)=A.outside;
S=struct('atmosphere_inputs',atmi,'atmos_param',{full},'Lat',Lat,'Long',Long, ...
    'outside',outside,'thermodynamic_source',A.thermodynamic_source,'input_identity',D.identity);
if ~memory_only
    assert(~isfile(file),'P3:SceneInputCache','Preserve existing input cache');
    p3_save_atomic(file,struct('S',S,'identity',identity));
    p3_write_md5_sidecar(file);
end
end

function unlock(lock,channel,handle)
lock.release();channel.close();handle.close();
end
