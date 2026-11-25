% Storage/identity only. No scene preprocessing, parallel pool, MEX or RT calls.
pdir='/home/heym/project/FY3G/DOTLRT_P3ICE_Pro';root=fileparts(mfilename('fullpath'));
addpath(fullfile(pdir,'functions'));maxNumCompThreads(1);
R=jsondecode(fileread(fullfile(root,'resume_compatibility.json')));
assert(strcmp(p3_file_md5(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_SeaLand.m')),R.current_main_md5));
for k=1:numel(R.completed)
 Q=load(R.completed(k).file,'meta_out');m=Q.meta_out;
 assert(m.nfail==0&&isequal(m.channels,1:26));
 hashes=m.asset_hashes;slot=strcmp(hashes(:,1),fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_SeaLand.m'));
 assert(nnz(slot)==1&&strcmp(hashes{slot,2},R.previous_main_md5));
 hashes{slot,2}=R.current_main_md5;
 config=m.run_config;config.input_identity=p3_hash_value(hashes);
 assert(~strcmp(p3_hash_value(config),m.run_identity),'Test must exercise the source identity change');
 hashes{slot,2}=R.previous_main_md5;config.input_identity=p3_hash_value(hashes);
 assert(strcmp(p3_hash_value(config),m.run_identity)&&strcmp(m.run_identity,R.completed(k).run_identity));
 config.beam=1-config.beam;
 assert(~strcmp(p3_hash_value(config),m.run_identity),'Changed physical options must not reuse');
end
[~,k]=min([R.completed.size]);assert(p3_tb_product('reuse',R.completed(k).file,R.completed(k).run_identity));
missing=fullfile(fileparts(fileparts(fileparts(pdir))),'not_a_scene'); %#ok<NASGU>
next=fullfile(fileparts(pdir),'data','snow_sea',R.next_scene,['DOTLRT_TB_' R.next_scene '_MPH_G16.mat']);
assert(~isfile(next));assert(~p3_tb_product('reuse',next,repmat('0',1,32)));
report=struct('passed',true,'completed_identity_roundtrips',numel(R.completed), ...
 'changed_option_rejected',true,'existing_payload_integrity_checked',R.completed(k).file, ...
 'next_scene',R.next_scene,'next_scene_requires_recompute',true,'RT_calls',0,'workers',0);
fid=fopen(fullfile(root,'resume_validation.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEALAND_RESUME_PASS completed=10 payload_check=1 changed_options_rejected=1 RT_calls=0 workers=0\n');
