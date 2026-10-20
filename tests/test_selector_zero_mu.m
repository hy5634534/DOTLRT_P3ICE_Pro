function test_selector_zero_mu()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
A=load(fullfile(pdir,'data','p3_psd_branch_audit.mat'),'tab');
% The frozen two-moment lookup has strictly positive mu at all positive-Fr
% grid nodes. At Fr=0, seg4 does not exist. Thus the corrected guard does
% not change choices for this lookup's rimed-ice branch.
assert(all(reshape(A.tab.itab(:,2:4,:,14)>0,[],1)));
for mu=[0 2]
    p=zeros(60,5);p(2,:)=[mu 1000 1e6 0.5 300];
    B=p3_seg4_select_col(1,1,p,L.habit_lut,L.meta,0.5,0.5,1e-6);
    [ch,~,~,fb]=p3_seg4_select_layer(0.5,300,mu,1000,1e6,L.habit_lut,L.meta,0.5,0.5,1e-6,2e-6);
    assert(height(B)==1&&B.choice_habit==ch&&B.flag_fallback==fb);
end
p(2,:)=[0 1000 1e6 0 0];
B=p3_seg4_select_col(1,1,p,L.habit_lut,L.meta,0.5,0.5,1e-6);assert(isempty(B));
fprintf('SELECTOR_ZERO_MU_PASS: valid exponential PSD accepted; frozen positive-Fr branch unaffected\n');
end
