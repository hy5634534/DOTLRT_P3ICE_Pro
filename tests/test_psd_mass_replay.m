function result=test_psd_mass_replay()
% Cross-check Python r against the existing MATLAB selector's mass integral.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'));
q=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F');
T=readtable(fullfile(pdir,'tests','psd_mass_audit_20261114_three_v2','ice.csv'));
T=T(ismember(T.channel,[9 23]) & T.segment==4 & T.saved_seg4_id>0 & T.coverage_mass_fraction>=.5,:);
maximum=0;
for i=1:height(T)
    G=q.F.groups{T.channel(i)};p=reshape(G.P3.p3inA(T.pixel(i),T.level(i),:),1,5);
    HL=G.C.LUT9(:,:,T.habit_id(i));meta=struct('nbin',nnz(HL(:,1)>0));
    [h,r]=p3_seg4_select_layer_cached(p(4),p(5),p(1),p(2),p(3),HL,meta,.5,.5,1e-6,8e-6);
    assert(~isempty(h));maximum=max(maximum,abs(r-T.r(i)));
end
assert(height(T)>0 && maximum<=1e-12,'P3:MassAuditReplay','Independent mass integration mismatch');
result=struct('rows',height(T),'max_abs_r_difference',maximum,'rt_calls',0);
fprintf('MASS_REPLAY_PASS rows=%d max_abs_r_difference=%.12g RT_calls=0\n',height(T),maximum);
end
