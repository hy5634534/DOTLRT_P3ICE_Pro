function result=run_p3_scene_all(config)
% All 26 channels: original spherical HG below 89 GHz; P3 MPH at/above 89 GHz.
if ~isfield(config,'mex_function')||strcmp(config.mex_function,'mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1')
    result=run_p3_scene_speed123(config);return;
end
if isfield(config,'mex_function')
    assert(strcmp(config.mex_function,'mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1'), ...
        'P3:AllChannelBackend','Use run_p3_scene_fast to reproduce earlier numerical backends');
end
p3_run_override=p3_resource_policy(config); %#ok<NASGU>
run(fullfile(fileparts(mfilename('fullpath')),'DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m'));
result=struct('file',TB_filename,'meta',meta_out);
end
