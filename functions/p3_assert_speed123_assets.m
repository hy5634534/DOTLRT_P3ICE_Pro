function p3_assert_speed123_assets(pdir)
% Gate the exact disk-cache change separately from approved approximations.
p3_assert_all_channel_assets(pdir);
file=fullfile(pdir,'results','speed123_native_v1.json');
assert(isfile(file),'P3:MissingSpeed123Regression','Complete native regression before adoption');
r=jsondecode(fileread(file));
assert(r.passed&&r.n_cases==36&&r.all_eight_outputs_bitwise,'P3:Speed123Regression','Incomplete exact native regression');
assert(isequal(sort([r.frequencies.freq]),[89 176.31 190.31]));
for k=1:3
    f=r.frequencies(k);
    assert(f.passed&&f.n_cases==12&&all([f.records.all_eight_outputs_bitwise])&&all([f.records.max_abs_K]==0));
end
assert(strcmp(r.mex_md5,p3_file_md5(fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1.mexa64'))), ...
    'P3:ChangedSpeed123Backend','Cached binary differs from tested binary');
p=p3_speed123_policy();q=jsondecode(fileread(fullfile(pdir,'results','all_high_frequency_regression_v1.mat.json')));
for k=1:numel(p.frequencies)
    f=q.frequencies(abs([q.frequencies.freq]-p.frequencies(k))<1e-9);
    assert(isscalar(f)&&f.max_abs_K<=p.maxTB&&f.median_abs_K<=p.medTB,'P3:Speed123Tolerance','Approved two-frequency limits exceeded');
end
end
