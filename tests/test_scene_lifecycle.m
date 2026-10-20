function test_scene_lifecycle()
% Synthetic product files only; no radiative transfer or full-scene run.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
root=tempname;mkdir(root);g=onCleanup(@()rmdir(root,'s')); %#ok<NASGU>
policy=struct('reuse_complete_result',true,'cleanup_completed_checkpoints',true, ...
    'pin_result',false,'manage_scene_cache',true,'cleanup_scene_cache',true);
sentinels={'scratch/softmie_tables_v1/shared.bin','scratch/tb_cache_speed123_v1/legacy.mat', ...
    'data/p3_main_mph_blocks/legacy.mat','data/scene_inputs/legacy.mat','results/old_freeze.mat'};
for k=1:numel(sentinels),p=fullfile(root,sentinels{k});mkdir(fileparts(p));fid=fopen(p,'w');fprintf(fid,'keep');fclose(fid);end
% Failed/interrupted tasks retain all resume dependencies.
failure_id=p3_hash_value('failure');[s,lock]=open(root,'failed',failure_id,policy);cp=populate(s);
failed_workspace=s.workspace.root;file=product(s,cp,1);p3_scene_store('finish',s,file);clear lock;
assert(isfolder(failed_workspace));
[s,lock]=open(root,'interrupted',failure_id,policy);
q=p3_checkpoint('open',s.checkpoint_root,p3_hash_value('channel'),'continue');assert(q.reused==1);
p3_scene_store('fail',s,'intentional interruption');clear lock;
% Pins prevent both local cleanup and cleanup triggered by another success.
pin=policy;pin.pin_result=true;
[s,lock]=open(root,'pinned',p3_hash_value('pinned'),pin);cp=populate(s);
pinned_workspace=s.workspace.root;file=product(s,cp,0);p3_scene_store('finish',s,file);clear lock;
assert(isfolder(pinned_workspace));
% A complete full product cleans its own cache.
id=p3_hash_value('complete');[s,lock]=open(root,'complete',id,policy);cp=populate(s);
workspace=s.workspace.root;file=product(s,cp,0);p3_scene_store('finish',s,file);clear lock;
assert(~isfolder(workspace));
assert(isfolder(failed_workspace)&&isfolder(pinned_workspace));
hash=p3_file_md5(file);[s,lock]=open(root,'reuse',id,policy);
assert(s.reused&&strcmp(s.result_file,file)&&strcmp(p3_file_md5(file),hash)&&~isfolder(workspace));clear lock;
for k=1:numel(sentinels),assert(strcmp(fileread(fullfile(root,sentinels{k})),'keep'));end
% Unknown files defer cleanup after committing a valid product, without partial deletion.
badid=p3_hash_value('unknown');[s,lock]=open(root,'unknown',badid,policy);cp=populate(s);
workspace=s.workspace.root;unknown=fullfile(workspace,'user_notes.txt');fid=fopen(unknown,'w');fprintf(fid,'keep');fclose(fid);
file=product(s,cp,0);lastwarn('');p3_scene_store('finish',s,file);[~,warn]=lastwarn;
assert(strcmp(warn,'P3:StoreCleanup')&&isfolder(cp.ch23)&&isfile(unknown));clear lock;
delete(unknown);[s,lock]=open(root,'retry_cleanup',badid,policy);
assert(s.reused&&~isfolder(workspace));clear lock;
% Symlinks cannot turn a managed cleanup into deletion outside its workspace.
badid=p3_hash_value('symlink');[s,lock]=open(root,'symlink',badid,policy);cp=populate(s);
workspace=s.workspace.root;link=fullfile(s.workspace.prep,['p3_main_mph_prep_g1_' p3_hash_value('link') '.mat']);
target=fullfile(root,'data','scene_inputs','legacy.mat');
[status,~]=system(sprintf('ln -s "%s" "%s"',target,link));assert(status==0);
file=product(s,cp,0);lastwarn('');p3_scene_store('finish',s,file);[~,warn]=lastwarn;
assert(strcmp(warn,'P3:StoreCleanup')&&isfolder(cp.ch23)&&strcmp(fileread(target),'keep'));clear lock;
delete(link);[s,lock]=open(root,'retry_symlink',badid,policy);assert(s.reused&&~isfolder(workspace));clear lock;
% New compact records preserve exact habit IDs and remove redundant diagnostics.
freeze=struct('version',3,'sel',array2table(zeros(3,14)), ...
    'channels',struct('prepcache','temporary','phash','same'), ...
    'inputs',struct('scene_input_cache','temporary','wrf','unchanged'));
choices=struct('key',id,'group',2,'path','MPH','fov',[1;2],'line',[1;1], ...
    'seg4ids',reshape(mod(1:120,10),60,2),'valid',[true;false]);
compact=p3_compact_freeze(freeze,choices);
assert(~isfield(compact,'sel')&&~isfield(compact.channels,'prepcache')&&~isfield(compact.inputs,'scene_input_cache'));
assert(isequal(double(compact.choice_groups.seg4ids),choices.seg4ids)&&strcmp(compact.inputs.wrf,'unchanged'));
fprintf('SCENE_LIFECYCLE_ASSERT_PASS full_cleanup=1 complete_reuse_without_cache=1 failed_resume=1 pins=1 shared_legacy_preserved=1 unsafe_tree_zero_deletions=1 deferred_cleanup_retry=1 compact_habits_exact=1 RT=0 workers=0 whole_scene=0\n');
end

function [s,guard]=open(root,run,id,policy)
[s,guard]=p3_scene_store('open',root,'fixture_scene','MPH',id,run,'continue',policy);
end
function cp=populate(s)
key=p3_hash_value('cache');file=fullfile(s.workspace.prep,['p3_main_mph_prep_g1_' key '.mat']);
p3_save_atomic(file,struct('fixture',true));
file=fullfile(s.workspace.atmosphere,[key '.mat']);p3_save_atomic(file,struct('fixture',true));p3_write_md5_sidecar(file);
p3_tb_cache('put',s.workspace.brightness,key,[250 249]);
q=p3_checkpoint('open',s.checkpoint_root,p3_hash_value('channel'),'continue');
if q.reused==0,r=repmat({0},1,24);r{1}='23|1|1';q=p3_checkpoint('append',q,r);end
cp=struct('ch23',q.folder);
end
function file=product(s,cp,nfail)
freeze=fullfile(s.run_dir,['freeze_' s.run_id '.mat']);p3_save_atomic(freeze,struct('fixture',true));
p3_write_md5_sidecar(freeze);p3_scene_store('freeze',s,freeze);
TbMap=repmat(250,[2 2 26]);TbMap_raw=TbMap;valid_mask=true(size(TbMap));valid_mask_raw=valid_mask;
meta_out=struct('scene',s.scene,'run_identity',s.identity, ...
    'freeze_file',freeze(numel(fullfile(s.project,'results'))+2:end),'channels',1:26, ...
    'nfail',nfail,'nrt',1,'nretry',0,'checkpoints',cp);
file=fullfile(s.run_dir,['result_' s.run_id '.mat']);
save(file,'TbMap','TbMap_raw','valid_mask','valid_mask_raw','meta_out','-v7.3');
end
