function assets=liquid_scene_assets(pdir,mode)
% Include experiment code and the independent binary in every result identity.
names={'liquid_scene_assets.m','liquid_scene_attach.m','liquid_scene_cached_brightness.m', ...
    'liquid_scene_native.m','run_liquid_psd_scene.m','private/liquid_psd_input.m','private/liquid_psd_parameters.m'};
assets=cellfun(@(n)fullfile(pdir,'tests',n),names,'UniformOutput',false);
assets{end+1}=fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64');
if nargin>1&&strcmp(mode,'joint')
    assets{end+1}=fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_JOINT_V1.mexa64');
end
end
