function test_psd_fast_path()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
S=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');ap=S.atmos_param;
A=load(fullfile(pdir,'data','p3_psd_branch_audit.mat'),'tab');
R=load(fullfile(pdir,'results','p3_softmie_lut_ref.mat'),'ref');cols=R.ref.cols;
times=zeros(size(cols,1),2);
for i=1:size(cols,1)
    fv=cols(i,1);li=cols(i,2);
    args={bm(ap{7}(fv,li,:)),bm(ap{9}(fv,li,:)),bm(ap{10}(fv,li,:)), ...
        bm(ap{22}(fv,li,:)),squeeze(S.atmosphere_inputs(fv,li,2:60,3)), ...
        squeeze(S.atmosphere_inputs(fv,li,2:60,2))*100,bm(ap{5}(fv,li,:)), ...
        zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),A.tab};
    t=tic;full=P3_PSD_reconstruct(args{:},struct(),NaN(59,1));times(i,1)=toc(t);
    t=tic;fast=P3_PSD_reconstruct(args{:},struct('check_numeric_integrals',false),NaN(59,1));times(i,2)=toc(t);
    names=setdiff(fieldnames(full),{'conv','opt'});
    for k=1:numel(names)
        assert(isequaln(full.(names{k}),fast.(names{k})),'P3:FastPSDDifference','Field changed: %s',names{k});
    end
    assert(full.conv.performed&&~fast.conv.performed&&all(isnan(fast.conv.Mint_rel(:))));
end
fprintf('PSD_FAST_PATH_PASS: all non-diagnostic fields bitwise identical, 20 columns; median time %.6f -> %.6f s\n', ...
    median(times(:,1)),median(times(:,2)));
end
function y=bm(x)
x=x(:);y=x;y(2:end)=0.5*(x(1:end-1)+x(2:end));
end
