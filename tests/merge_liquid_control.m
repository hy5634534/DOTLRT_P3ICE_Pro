function file=merge_liquid_control(lowfile,folder)
% Old channels 3:26 are reused only with identical physical input provenance.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
scene='20240113_1844_1150to1250';
source=fullfile(fileparts(pdir),'data','snow_sea',scene,['DOTLRT_TB_' scene '_MPH_G16.mat']);
old=load(source);live=load(lowfile);assert(old.meta_out.nfail==0&&live.meta_out.nfail==0);
assert(isequal(old.meta_out.channels(:)',1:26)&&isequal(live.meta_out.channels(:)',1:2));
assert(strcmp(old.meta_out.run_config.rt_profile,live.meta_out.run_config.rt_profile));
assert(old.meta_out.run_config.rt_num_streams==live.meta_out.run_config.rt_num_streams);
routes=live.meta_out.run_config.routes;assert(all([routes.freqs]==10.65));
assert(strcmp(old.meta_out.run_config.scene_inputs,live.meta_out.run_config.scene_inputs));
assert(isequaln(old.meta_out.habit_mapping,live.meta_out.habit_mapping));
for name={'TA_MWRI_imag','TA_MWRI_sound','Lat_MWRI_imag','Long_MWRI_imag','Lat_MWRI_sound','Long_MWRI_sound'}
    n=name{1};assert(isequaln(old.(n),live.(n)),'P3:LiquidControlInputs','Control inputs differ');
end
q=old;
for name={'TbMap','TbMap_raw','valid_mask','valid_mask_raw'}
    n=name{1};q.(n)(:,:,1:2)=live.(n)(:,:,1:2);
end
for ch=1:2
    n=sprintf('ch%d',ch);
    q.TbMap_sb.(n)=live.TbMap_sb.(n);q.beam_meta.(n)=live.beam_meta.(n);
end
q.Bias_OMB(1:2)=live.Bias_OMB(1:2);q.RMSE_OMB(1:2)=live.RMSE_OMB(1:2);
q.meta_out=live.meta_out;q.meta_out.channels=1:26;q.meta_out.habit_mapping=old.meta_out.habit_mapping;
q.meta_out.backend_choices=old.meta_out.backend_choices;
for ch=1:2,n=sprintf('ch%d',ch);q.meta_out.backend_choices.(n)=live.meta_out.backend_choices.(n);end
q.meta_out.run_config.channels=1:26;q.meta_out.run_config.routes=p3_all_channel_routes(1:26);
q.meta_out.run_config.reused_channels=3:26;q.meta_out.run_config.reused_result_md5=p3_file_md5(source);
q.meta_out.run_identity=p3_hash_value(q.meta_out.run_config);
q.meta_out.reused_result=source;q.meta_out.reused_channels=3:26;q.meta_out.current_RT_channels=1:2;
q.meta_out.reuse_basis='Identical descriptor identity; frozen optics/ice configuration; 3-column channels3:26 replay exact; frequency correction confined to CH1/2';
q.freeze=old.freeze;q.freeze.run_identity=q.meta_out.run_identity;q.freeze.run_config=q.meta_out.run_config;
q.freeze.selection_source=source;
file=fullfile(folder,['DOTLRT_TB_' scene '_MPH_G16_LiquidControl_F1065.mat']);
p3_tb_product('write',file,q,'continue');
fprintf('LIQUID_CONTROL_MERGE_PASS computed_channels=1:2 reused_channels=3:26 physical_inputs_identical=1\n');
end
