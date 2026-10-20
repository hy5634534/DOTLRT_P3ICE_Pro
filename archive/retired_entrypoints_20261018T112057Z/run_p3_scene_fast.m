function result=run_p3_scene_fast(config)
% Versioned entry for cached selection and accepted shared-optics backends.
p3_run_override=p3_resource_policy(config); %#ok<NASGU>
run(fullfile(fileparts(mfilename('fullpath')),'DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH_fast.m'));
result=struct('file',TB_filename,'meta',meta_out);
end
