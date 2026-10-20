function result=run_p3_scene_speed123(config)
% Versioned optimizations; does not resume any paused task.
name='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1';
if isfield(config,'mex_function')
    assert(strcmp(config.mex_function,name),'P3:Speed123Backend','Use the historical entry for older backends');
end
config.mex_function=name;
p3_run_override=p3_resource_policy(config); %#ok<NASGU>
run(fullfile(fileparts(mfilename('fullpath')),'DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m'));
result=struct('file',TB_filename,'meta',meta_out);
end
