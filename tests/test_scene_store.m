function test_scene_store()
% Synthetic artifacts only: no production data, MEX, parallel pool or whole scene.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
root=tempname;mkdir(root);g=onCleanup(@()rmdir(root,'s')); %#ok<NASGU>
policy=struct('reuse_complete_result',true,'cleanup_completed_checkpoints',true,'pin_result',false);
id=p3_hash_value('scene-store-fixture');
% A verified full product commits before checkpoint deletion; reuse creates no duplicate.
[s,lock]=open(root,'r001',id,'continue',policy);cp=checkpoint(s);
[file,freeze]=product(s,cp,0);s=p3_scene_store('finish',s,file);
assert(s.complete&&~isfolder(cp.ch23)&&isfile(freeze)&&isfile([freeze '.md5']));
hash=p3_file_md5(file);clear lock;
[s,lock]=open(root,'r002',id,'continue',policy);
assert(s.reused&&strcmp(s.result_file,file)&&strcmp(p3_file_md5(file),hash));
assert(~isfolder(fullfile(s.root,'full',id,'runs','r002')));clear lock;
% Explicit overwrite retains the original product and makes a separate version.
[s,lock]=open(root,'r003',id,'overwrite',policy);cp=checkpoint(s);
[new,~]=product(s,cp,0);p3_scene_store('finish',s,new);assert(isfile(file)&&~strcmp(new,file));clear lock;
% A corrupt complete product is preserved but cannot be returned as a valid cache.
fid=fopen(new,'ab');fwrite(fid,uint8(17));fclose(fid);
[s,lock]=open(root,'r004',id,'continue',policy);assert(~s.reused&&isfile(new));
% A failed run retains resumable immutable blocks, without becoming latest_full.
cp=checkpoint(s);[failed,~]=product(s,cp,1);s=p3_scene_store('finish',s,failed);assert(~s.complete&&isfolder(cp.ch23));clear lock;
[s,lock]=open(root,'r005',id,'continue',policy);assert(~s.reused);
q=p3_checkpoint('open',s.checkpoint_root,p3_hash_value('channel23'),'continue');assert(q.reused==1);
p3_scene_store('fail',s,'intentional interruption');clear lock;
% The scene lock prevents two writers, and failure remains visible in the index.
[s,lock]=open(root,'r006',id,'continue',policy);
rejected=false;try,open(root,'r007',id,'continue',policy);catch e,rejected=strcmp(e.identifier,'P3:StoreBusy');end
assert(rejected);p3_scene_store('fail',s,'lock fixture');clear lock;
idx=jsondecode(fileread(s.index_file));assert(any(strcmp({idx.entries.status},'interrupted')));
% A legacy/external attempt must never be removed, even if named in result metadata.
[s,lock]=open(root,'r008',id,'continue',policy);
legacy=fullfile(root,'data','p3_main_mph_blocks');q=p3_checkpoint('open',legacy,p3_hash_value('legacy'),'continue');
q=p3_checkpoint('append',q,row());cp=struct('ch23',q.folder);
[file,~]=product(s,cp,0);lastwarn('');p3_scene_store('finish',s,file);
[~,warn]=lastwarn;assert(strcmp(warn,'P3:StoreCleanup')&&isfolder(q.folder));clear lock;
rejected=false;try,open(root,'../escape',id,'continue',policy);catch e,rejected=strcmp(e.identifier,'P3:StorePath');end
assert(rejected);
fprintf('SCENE_STORE_ASSERT_PASS full_reuse=1 overwrite_preserves=1 corrupt_rejected=1 failed_resume=1 lock=1 external_checkpoints_preserved=1 RT=0 workers=0\n');
end

function [s,lock]=open(root,run,id,mode,policy)
[s,lock]=p3_scene_store('open',root,'20240113_fixture','MPH',id,run,mode,policy);
end
function cp=checkpoint(s)
q=p3_checkpoint('open',s.checkpoint_root,p3_hash_value('channel23'),'continue');
if q.reused==0,q=p3_checkpoint('append',q,row());end
cp=struct('ch23',q.folder);
end
function r=row(),r=repmat({0},1,24);r{1}='23|1|1';end
function [file,freeze]=product(s,cp,nfail)
freeze=fullfile(s.run_dir,['freeze_' s.run_id '.mat']);
p3_save_atomic(freeze,struct('fixture',true));p3_write_md5_sidecar(freeze);
p3_scene_store('freeze',s,freeze);
TbMap=repmat(250,[2 2 26]);TbMap_raw=TbMap;valid_mask=true(size(TbMap));valid_mask_raw=valid_mask;
relative=freeze(numel(fullfile(s.project,'results'))+2:end);
meta_out=struct('scene',s.scene,'run_identity',s.identity, ...
    'freeze_file',relative,'channels',23,'nfail',nfail,'nrt',1,'nretry',0,'checkpoints',cp);
file=fullfile(s.run_dir,['result_' s.run_id '.mat']);
save(file,'TbMap','TbMap_raw','valid_mask','valid_mask_raw','meta_out','-v7.3');
end
