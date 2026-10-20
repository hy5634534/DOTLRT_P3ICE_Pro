function result=run_p3_scene(config)
% Default mixed 26-channel entry with verified speed123 optimizations.
modern={'mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1','mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1'};
if isfield(config,'mex_function')&&~ismember(config.mex_function,modern)
    result=run_p3_scene_fast(config);
else
    result=run_p3_scene_all(config);
end
end
