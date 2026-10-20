function test_finalize_channel()
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'));
[i,j]=ndgrid(1:21,1:11);raw=180+20*mod(i,3)+j;obs=250+0*i;
for ch=[9 23]
    cube=nan(21,11,26);cube(:,:,ch)=raw;
    legacy=DOTLRT_MWRI_beam_convolve(cube);
    [tb,m,b,r,meta]=p3_finalize_channel(raw,obs,true(size(raw)),ch,true);
    assert(max(abs(tb(:)-reshape(legacy(:,:,ch),[],1)))<1e-10);
    assert(all(m(:))&&meta.applied);
    d=obs(m)-tb(m);assert(abs(b-mean(d))<1e-12&&abs(r-sqrt(mean(d.^2)))<1e-12);
end
raw=240*ones(21,11);raw(11,6)=NaN;
[tb,m]=p3_finalize_channel(raw,obs,isfinite(raw),23,true);
assert(~m(11,6)&&isnan(tb(11,6)));
assert(nnz(m)>0.8*numel(m));assert(max(abs(tb(m)-240))<1e-10);
assert(all(isfinite(tb(m))));
[tb,m,b,r]=p3_finalize_channel(raw,obs,isfinite(raw),23,false);
assert(isequaln(tb,raw)&&isequal(m,isfinite(raw))&&b==10&&r==10);
[tb,m,b,r]=p3_finalize_channel(nan(21,11),obs,false(21,11),26,true);
assert(~any(m(:))&&all(isnan(tb(:)))&&isnan(b)&&isnan(r));
fprintf('FINALIZE_CHANNEL_PASS: legacy parity, missing support, center mask and final-field statistics\n');
end
