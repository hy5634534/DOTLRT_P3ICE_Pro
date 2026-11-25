function report=test_liquid_control_merge(folder)
% Synthetic CH1/2 replacements in a copy of a real product test storage/provenance only.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'),fullfile(pdir,'tests'));
assert(~isfolder(folder));mkdir(folder);
scene='20240113_1844_1150to1250';source=fullfile(fileparts(pdir),'data','snow_sea',scene,['DOTLRT_TB_' scene '_MPH_G16.mat']);
old=load(source);q=old;q.TbMap(:,:,1:2)=q.TbMap(:,:,1:2)+.1;q.TbMap_raw(:,:,1:2)=q.TbMap_raw(:,:,1:2)+.1;
q.meta_out.channels=1:2;q.meta_out.run_config.channels=1:2;q.meta_out.run_config.routes=p3_all_channel_routes(1:2);
q.meta_out.run_identity=p3_hash_value(q.meta_out.run_config);q.freeze.run_identity=q.meta_out.run_identity;
low=fullfile(folder,'synthetic_low.mat');p3_tb_product('write',low,q,'continue');
file=merge_liquid_control(low,folder);r=load(file);
assert(isequaln(r.TbMap(:,:,3:26),old.TbMap(:,:,3:26))&&isequaln(r.TbMap_raw(:,:,3:26),old.TbMap_raw(:,:,3:26)));
assert(isequaln(r.TbMap(:,:,1:2),q.TbMap(:,:,1:2))&&isequaln(r.TbMap_raw(:,:,1:2),q.TbMap_raw(:,:,1:2)));
assert(p3_tb_product('reuse',file,r.meta_out.run_identity));
report=struct('passed',true,'synthetic_replacements_only',true,'reused_channels_exact',true,'published',false);
fid=fopen(fullfile(folder,'summary.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('LIQUID_CONTROL_STORAGE_PASS reused24_exact=1 replaced2_exact=1 product_reload=1 scientific_RT=0\n');
end
