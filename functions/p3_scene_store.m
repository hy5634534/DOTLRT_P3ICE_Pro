function [s,guard]=p3_scene_store(action,varargin)
% Managed future artifacts only. Immutable products/freezes; mutable JSON index.
% One OS file lock per scene/physics; the OS releases it after a process crash.
guard=[];
switch action
    case 'open'
        [s,guard]=open_store(varargin{:});
    case 'freeze'
        s=varargin{1};file=varargin{2};
        inside(s.run_dir,file);assert(isfile(file)&&isfile([file '.md5']),'P3:StoreFreeze','Missing freeze/checksum');
        idx=read_index(s);k=find_run(idx,s);e=idx.entries(k);
        e.freeze_file=relative(s.project,file);e.freeze_md5=p3_file_md5(file);
        assert(check_sidecar(file,e.freeze_md5),'P3:StoreFreeze','Freeze checksum mismatch');
        e.freeze_checksum_md5=p3_file_md5([file '.md5']);idx.entries(k)=e;write_json(s.index_file,idx);
    case 'finish'
        s=finish_store(varargin{1},varargin{2});
    case 'fail'
        s=varargin{1};idx=read_index(s);k=find_run(idx,s);
        if strcmp(idx.entries(k).status,'running'),idx.entries(k).status='interrupted';end
        idx.entries(k).message=varargin{2};
        write_json(s.index_file,idx);
    otherwise
        error('P3:StoreAction','Unknown scene-store action: %s',action);
end
end

function [s,guard]=open_store(project,scene,physics,identity,run_id,mode,policy)
project=canonical(project);safe_name(scene);safe_name(physics);safe_name(run_id);
for name={'manage_scene_cache','cleanup_scene_cache'}
    if ~isfield(policy,name{1}),policy.(name{1})=false;end
end
assert(~isempty(regexp(identity,'^[0-9a-f]{32}$','once')),'P3:StoreIdentity','Expected full content identity');
assert(ismember(mode,{'continue','overwrite'}),'P3:InvalidMode','Invalid mode');
for name={'reuse_complete_result','cleanup_completed_checkpoints','pin_result','manage_scene_cache','cleanup_scene_cache'}
    value=policy.(name{1});assert(isscalar(value)&&ismember(value,[0 1]),'P3:StorePolicy','Invalid store policy');
end
root=fullfile(project,'results','scenes',scene,physics);inside(project,root);
if ~isfolder(root),mkdir(root);end
lock_file=java.io.RandomAccessFile(fullfile(root,'.store.lock'),'rw');channel=lock_file.getChannel();
try
    lock=channel.tryLock();
catch ME
    channel.close();lock_file.close();error('P3:StoreBusy','Scene store is busy: %s',ME.message);
end
if isempty(lock),channel.close();lock_file.close();error('P3:StoreBusy','Another process owns %s',root);end
guard=onCleanup(@()unlock(lock,channel,lock_file));
kind='full';
s=struct('project',project,'scene',scene,'physics',physics,'identity',identity, ...
    'run_id',run_id,'policy',policy,'root',root, ...
    'index_file',fullfile(root,'index.json'),'reused',false,'result_file','', ...
    'run_dir',fullfile(root,kind,identity,'runs',run_id), ...
    'checkpoint_root',fullfile(project,'data','scene_checkpoints',scene,physics,identity));
if policy.manage_scene_cache
    s.workspace=p3_scene_workspace('location',project,scene,physics,identity);
    s.checkpoint_root=s.workspace.checkpoints;
end
if isfile(s.index_file)
    idx=read_index(s);
else
    idx=struct('schema',1,'project',project,'scene',scene,'physics',physics, ...
        'latest_full','','entries',repmat(empty_entry(),0,1));
end
for k=1:numel(idx.entries)
    if strcmp(idx.entries(k).status,'running')
        idx.entries(k).status='interrupted';idx.entries(k).message='Previous process exited before a verified result';
    end
end
if strcmp(mode,'continue')&&policy.reuse_complete_result
    for k=numel(idx.entries):-1:1
        e=idx.entries(k);
        if strcmp(e.identity,identity)&&strcmp(e.kind,kind)
            if strcmp(e.status,'complete')
                if valid_record(s,e)
                    s.reused=true;s.result_file=fullfile(project,e.result_file);
                    s.run_dir=fileparts(s.result_file);
                    idx.entries(k).pinned=e.pinned||logical(policy.pin_result);
                    idx=cleanup_workspaces(s,idx,k);
                    write_json(s.index_file,idx);return;
                end
                idx.entries(k).status='invalid_complete';
                idx.entries(k).message='Product or freeze integrity check failed; preserved for inspection';
            end
            % An interrupted overwrite must resume that attempt, not silently return an older success.
            break;
        end
    end
end
inside(root,s.run_dir);assert(~isfolder(s.run_dir),'P3:StoreRunExists','Preserve an existing run directory');mkdir(s.run_dir);
if policy.manage_scene_cache
    s.workspace=p3_scene_workspace('open',project,scene,physics,identity);
end
inside(project,s.checkpoint_root);if ~isfolder(s.checkpoint_root),mkdir(s.checkpoint_root);end
owner=fullfile(s.checkpoint_root,'.p3_scene_owner.json');
expected=struct('schema',1,'project',project,'scene',scene,'physics',physics,'identity',identity);
if isfile(owner)
    assert(isequaln(jsondecode(fileread(owner)),expected),'P3:StoreOwner','Checkpoint ownership mismatch');
else
    assert(numel(dir(s.checkpoint_root))==2,'P3:StoreOwner','Do not adopt an unmarked checkpoint directory');
    write_json(owner,expected);
end
e=empty_entry();e.run_id=run_id;e.identity=identity;e.kind=kind;e.created_utc=utc_now();
if policy.manage_scene_cache,e.workspace_root=relative(project,s.workspace.root);end
e.status='running';e.pinned=logical(policy.pin_result);idx.entries(end+1)=e;
write_json(s.index_file,idx);
end

function s=finish_store(s,file)
inside(s.run_dir,file);assert(isfile(file),'P3:StoreResult','Missing result');
idx=read_index(s);k=find_run(idx,s);e=idx.entries(k);
assert(strcmp(e.status,'running')&&~isempty(e.freeze_file),'P3:StoreState','Freeze must be registered before completion');
F=fullfile(s.project,e.freeze_file);assert(strcmp(p3_file_md5(F),e.freeze_md5)&&check_sidecar(F,e.freeze_md5), ...
    'P3:StoreFreeze','Freeze changed during computation');
R=load(file,'meta_out','TbMap','TbMap_raw','valid_mask','valid_mask_raw');
names={'meta_out','TbMap','TbMap_raw','valid_mask','valid_mask_raw'};
assert(all(isfield(R,names)),'P3:StoreResult','Incomplete result schema');m=R.meta_out;
assert(strcmp(m.run_identity,s.identity)&&strcmp(m.scene,s.scene), ...
    'P3:StoreResult','Result identity/scene mismatch');
assert(strcmp(fullfile(s.project,'results',m.freeze_file),F),'P3:StoreFreeze','Result points to another freeze');
validateattributes(m.channels,{'numeric'},{'vector','integer','>=',1,'<=',26});
assert(numel(unique(m.channels))==numel(m.channels),'P3:StoreResult','Duplicate result channels');
assert(isequal(size(R.TbMap),size(R.valid_mask),size(R.TbMap_raw),size(R.valid_mask_raw)) ...
    &&size(R.TbMap,3)==26,'P3:StoreResult','Result array/mask dimensions differ');
counts=zeros(1,numel(m.channels));
for j=1:numel(m.channels)
    ch=m.channels(j);mask=logical(R.valid_mask(:,:,ch));raw=logical(R.valid_mask_raw(:,:,ch));
    v=R.TbMap(:,:,ch);u=R.TbMap_raw(:,:,ch);
    assert(all(isfinite(v(mask)))&&all(isfinite(u(raw))),'P3:StoreResult','Nonfinite valid brightness temperature');
    counts(j)=nnz(mask);
end
e.result_file=relative(s.project,file);e.result_md5=p3_file_md5(file);e.valid_counts=counts;
e.channels=m.channels;e.nfail=m.nfail;e.nrt=m.nrt;e.nretry=m.nretry;
if isfield(m,'checkpoints'),e.checkpoints=m.checkpoints;end
images=dir(fullfile(s.run_dir,'*.png'));e.images=arrayfun(@(x)relative(s.project,fullfile(x.folder,x.name)),images,'UniformOutput',false);
e.status='failed';if m.nfail==0&&all(counts>0),e.status='complete';end
idx.entries(k)=e;
if strcmp(e.status,'complete')
    idx.latest_full=e.result_file;
end
% Commit the verified immutable product before any authorized cleanup.
write_json(s.index_file,idx);s.result_file=file;s.complete=strcmp(e.status,'complete');
if ~s.complete,return;end
if s.policy.manage_scene_cache&&s.policy.cleanup_scene_cache
    idx=cleanup_workspaces(s,idx,k);
elseif s.policy.cleanup_completed_checkpoints&&~e.pinned
    try
        clean_checkpoints(s,e.checkpoints);idx.entries(k).checkpoints_cleaned=true;
    catch ME
        idx.entries(k).message=['Checkpoint cleanup deferred: ' ME.message];
        warning('P3:StoreCleanup','%s',idx.entries(k).message);
    end
end
write_json(s.index_file,idx);
end

function idx=cleanup_workspaces(s,idx,current)
% A completed full-grid product authorizes cleanup, never a failure.
% Already-cleaned or already-absent workspaces are skipped without a reference scan.
trigger=idx.entries(current);
if ~s.policy.manage_scene_cache||~s.policy.cleanup_scene_cache|| ...
        ~s.policy.cleanup_completed_checkpoints|| ...
        ~strcmp(trigger.status,'complete')||trigger.pinned,return;end
refcache=[];
identities=unique({idx.entries.identity});
for j=1:numel(identities)
    group=find(strcmp({idx.entries.identity},identities{j}));last=group(end);e=idx.entries(last);
    if ~ismember(e.status,{'complete','preview_pruned'})||isempty(e.workspace_root)|| ...
            any([idx.entries(group).pinned])||e.workspace_cleaned,continue;end
    if isfile(fullfile(s.project,fileparts(e.result_file),'PIN')),continue;end
    W=p3_scene_workspace('location',s.project,s.scene,s.physics,e.identity);
    if ~isfolder(W.root)
        for k=group,idx.entries(k).workspace_cleaned=true;end
        continue;
    end
    if ~strcmp(e.identity,s.identity)
        if isempty(refcache),refcache=reference_scan(s);end
        if referenced(e,refcache),continue;end
    end
    try
        assert(strcmp(fullfile(s.project,e.workspace_root),W.root),'P3:WorkspaceOwner','Index workspace location mismatch');
        p3_scene_workspace('clean',s.project,s.scene,s.physics,e.identity);
        for k=group,idx.entries(k).workspace_cleaned=true;idx.entries(k).checkpoints_cleaned=true;end
    catch ME
        idx.entries(last).message=['Scene cache cleanup deferred: ' ME.message];
        warning('P3:StoreCleanup','%s',idx.entries(last).message);
    end
end
end

function clean_checkpoints(s,checkpoints)
owner=fullfile(s.checkpoint_root,'.p3_scene_owner.json');
assert(isfile(owner),'P3:StoreOwner','Only explicitly managed checkpoint attempts may be removed');
o=jsondecode(fileread(owner));assert(strcmp(o.identity,s.identity)&&strcmp(o.project,s.project),'P3:StoreOwner','Wrong checkpoint owner');
names=fieldnames(checkpoints);
% Validate every attempt first; a malformed list must cause zero deletions.
folders=cell(size(names));
for k=1:numel(names)
    p=checkpoints.(names{k});inside(s.checkpoint_root,p);folders{k}=p;
    [parent,name]=fileparts(p);[root,key]=fileparts(parent);
    assert(strcmp(root,s.checkpoint_root)&&~isempty(regexp(key,'^[0-9a-f]{32}$','once')) ...
        &&startsWith(name,'attempt_'),'P3:StoreCheckpoint','Unexpected checkpoint location');
    assert(isfolder(p),'P3:StoreCheckpoint','Missing checkpoint attempt');files=dir(p);files=files(~ismember({files.name},{'.','..'}));
    assert(~any([files.isdir])&&all(~cellfun('isempty',regexp({files.name},'^b_[0-9]{8}\.mat$','once'))), ...
        'P3:StoreCheckpoint','Unexpected files in managed attempt');
    for j=1:numel(files),inside(p,fullfile(p,files(j).name));end
end
for k=1:numel(folders),rmdir(folders{k},'s');end
end

function refcache=reference_scan(s)
% One content scan per finish; shared across all candidate identities.
refcache=struct('contents',{{}});
patterns={fullfile(s.project,'tests','**','*.m'),fullfile(s.project,'tests','**','*.py'), ...
    fullfile(s.project,'analysis','*.py'),fullfile(s.project,'results','*.json'),fullfile(s.project,'logs','*.json')};
for k=1:numel(patterns)
    files=dir(patterns{k});
    for j=1:numel(files)
        refcache.contents{end+1}=fileread(fullfile(files(j).folder,files(j).name)); %#ok<AGROW>
    end
end
end

function yes=referenced(e,refcache)
paths=[{e.result_file},reshape(e.images,1,[])];yes=false;
for n=1:numel(paths)
    [~,name,ext]=fileparts(paths{n});
    for j=1:numel(refcache.contents)
        if contains(refcache.contents{j},[name ext]),yes=true;return;end
    end
end
end

function yes=valid_record(s,e)
file=fullfile(s.project,e.result_file);freeze=fullfile(s.project,e.freeze_file);
safe_name(e.run_id);assert(ismember(e.kind,{'full','preview'})&&~isempty(regexp(e.identity,'^[0-9a-f]{32}$','once')), ...
    'P3:StoreIndex','Invalid indexed run identity/kind');
expected=fullfile(s.root,e.kind,e.identity,'runs',e.run_id);
inside(expected,file);inside(expected,freeze);
yes=isfile(file)&&isfile(freeze)&&isfile([freeze '.md5']);
if yes
    yes=strcmp(p3_file_md5(file),e.result_md5)&&strcmp(p3_file_md5(freeze),e.freeze_md5) ...
        &&strcmp(p3_file_md5([freeze '.md5']),e.freeze_checksum_md5)&&check_sidecar(freeze,e.freeze_md5);
end
end

function yes=check_sidecar(file,hash)
yes=false;if ~isfile([file '.md5']),return;end
txt=fileread([file '.md5']);if numel(txt)>=32,yes=strcmp(txt(1:32),hash);end
end

function idx=read_index(s)
idx=jsondecode(fileread(s.index_file));
assert(idx.schema==1&&strcmp(idx.project,s.project)&&strcmp(idx.scene,s.scene)&&strcmp(idx.physics,s.physics), ...
    'P3:StoreIndex','Index ownership/schema mismatch');
if isempty(idx.entries),idx.entries=repmat(empty_entry(),0,1);end
defaults=empty_entry();names=fieldnames(defaults);
for j=1:numel(names)
    if ~isfield(idx.entries,names{j})
        for k=1:numel(idx.entries),idx.entries(k).(names{j})=defaults.(names{j});end
    end
end
% JSON represents empty cell arrays/structs as [] / {}; normalize fields used later.
for k=1:numel(idx.entries)
    if isempty(idx.entries(k).images),idx.entries(k).images={};end
    if isempty(idx.entries(k).checkpoints),idx.entries(k).checkpoints=struct();end
end
end

function k=find_run(idx,s)
k=find(strcmp({idx.entries.run_id},s.run_id));assert(isscalar(k),'P3:StoreState','Unknown/duplicate run');
end

function e=empty_entry()
e=struct('run_id','','identity','','kind','','status','','created_utc','', ...
    'result_file','','result_md5','','freeze_file','','freeze_md5','','freeze_checksum_md5','', ...
    'pinned',false,'channels',[],'valid_counts',[],'nfail',0,'nrt',0,'nretry',0, ...
    'checkpoints',struct(),'checkpoints_cleaned',false,'images',{{}},'message','');
e.workspace_root='';e.workspace_cleaned=false;
end

function write_json(file,value)
folder=fileparts(file);tmp=[tempname(folder) '.json'];
g=onCleanup(@()remove_tmp(tmp)); %#ok<NASGU>
[fid,msg]=fopen(tmp,'w','n','UTF-8');assert(fid>=0,'P3:StoreWrite','%s',msg);
try,n=fprintf(fid,'%s\n',jsonencode(value));catch ME,fclose(fid);rethrow(ME);end
closed=fclose(fid);assert(n>0&&closed==0,'P3:StoreWrite','Cannot write index');
% Only manager-owned metadata is replaceable; result/freeze files never use this path.
[ok,msg]=movefile(tmp,file,'f');assert(ok,'P3:StoreWrite','%s',msg);
end

function inside(root,path)
root=canonical(root);expected=char(java.io.File(path).getAbsolutePath());actual=canonical(path);
assert(strcmp(expected,actual)&&startsWith(actual,[root filesep]),'P3:StorePath','Refuse external/symlink path: %s',path);
end
function p=canonical(p),p=char(java.io.File(p).getCanonicalPath());end
function p=relative(root,file),inside(root,file);p=file(numel(root)+2:end);end
function safe_name(s),assert(ischar(s)&&~isempty(regexp(s,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')),'P3:StorePath','Unsafe scene/run name');end
function s=utc_now(),s=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSSSSS''Z'''));end
function remove_tmp(f),if isfile(f),delete(f);end,end
function unlock(lock,channel,file),lock.release();channel.close();file.close();end
