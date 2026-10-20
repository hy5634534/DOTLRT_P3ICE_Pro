function p3_assert_all_channel_assets(pdir,reference_online)
% Mixed HG/MPH entry requires immutable kernels and a completed frequency test.
if nargin<2,reference_online=false;end
p3_assert_approved_dd4(pdir,'mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1');
assert(strcmp(p3_file_md5(fullfile(pdir,'mex','mex_matlab_mrt_spherical_HG_reference.mexa64')), ...
    '1fad96182e2002a336165dc61a80f835'),'P3:ChangedHGBackend','Original spherical MEX changed');
assert(strcmp(p3_file_md5(fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1.mexa64')), ...
    '19877d82db6c3899f631fd324b5eb52e'),'P3:ChangedOnlineBackend','Exact 4 um reference changed');
assert(strcmp(p3_file_md5(fullfile(pdir,'data','habit_lut_allfreq_v1.mat')), ...
    '55923606eaaec850926ec1beb6876373'),'P3:ChangedFrequencyBank','Frequency bank differs from tested data');
% Reference mode never uses the approximate soft-Mie lookup at any frequency.
% It can therefore be used to produce the independent integration reference.
if reference_online,return;end
file=fullfile(pdir,'results','all_high_frequency_regression_v1.mat');
assert(isfile(file),'P3:MissingAllFrequencyRegression','Complete high-frequency regression is required');
Q=load(file,'report');r=Q.report;
assert(r.passed&&r.n_cases==204&&numel(r.frequencies)==17,'P3:FailedAllFrequencyRegression','Incomplete high-frequency coverage');
routes=p3_all_channel_routes([9 10 19:26]);expected=unique(round([routes.freqs],7));
assert(all(abs(sort([r.frequencies.freq])-expected)<1e-9));
R=load(fullfile(pdir,'results','p3_softmie_lut_ref.mat'),'ref');
for k=1:17
    f=r.frequencies(k);
    assert(f.passed&&f.n_cases==12&&strcmp(f.bank_md5,'55923606eaaec850926ec1beb6876373') ...
        &&strcmp(f.fast_md5,'050ac71048c1477e953128ede6602388') ...
        &&strcmp(f.online_md5,'19877d82db6c3899f631fd324b5eb52e'));
    assert(isequaln(f.tolerances,R.ref.tols),'P3:ChangedTolerance','Frozen LUT tolerances changed');
    assert(f.lookup_accepted==(f.max_abs_K<=R.ref.tols.maxTB&&f.median_abs_K<=R.ref.tols.medTB));
end
end
