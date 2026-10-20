function out=p3_low_hg_rt(orbit,zenith,spec,nstreams,nangles,surface,nz,atmosphere)
% Exact original spherical-project interface. Final input is phase_matrix=0.
out=cell(1,8);
[out{:}]=mex_matlab_mrt_spherical_HG_reference(orbit,zenith,1,spec, ...
    nstreams,nangles,surface,nz,atmosphere,0);
end
