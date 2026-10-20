function report=compare_control_backends(candidate,prepfile,freqs)
% Same exact inputs/rules, online reference vs candidate in S1/S3/MPH modes.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
P=load(prepfile,'P3');P=P.P3;
S=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');ap=S.atmos_param;
C=load(fullfile(pdir,'data','obschain_cache_v1.mat'));C=C.C;
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
MP=load(fullfile(pdir,'data','habit_selection_map_L3.mat'));m=MP.map;
sel=zeros(4,11);
sel(1,:)=[1 1 m.seg2_edges(1) m.seg2_habit(1) m.seg2_habit(2) 0 0 m.seg2_fallback m.seg2_valid 0];
sel(2,:)=[0 2 m.seg4_edges(1) m.seg4_habit(1) m.seg4_edges(2) m.seg4_habit(2) m.seg4_habit(3) m.seg4_fallback m.seg4_valid m.seg4_rho_rime_thr];
F=load(fullfile(pdir,'data','fastem_5.mat'));names=fieldnames(F);f5=F.(names{1});
if nargin<3,freqs=[164.75 166.25];end
modes={'S1','S3','MPH'};fn=str2func(candidate);
TB=zeros(3,3,numel(freqs),2);scr=tempname;mkdir(scr);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(scr);
for i=1:3
    fv=P.fv(i);li=P.li(i);p3in=squeeze(P.p3inA(i,:,:));ids=P.seg4ids(:,i);
    for j=1:numel(freqs)
        sf=zeros(9,3);
        for a=1:9
            ang=(a-1)*10;
            [~,r]=calcemis(freqs(j),ang,0,1,[ap{14}(fv,li) f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
            sf(a,:)=[ang r(1) r(2)];
        end
        for k=1:3
            hf=1;flags=[1 0 0 1];
            if k==1,hf=0;flags=[0 0 0 0];end
            if k==2,flags=[1 0 0 0];end
            args={407,C.obs.Zen(fv,li),1,[freqs(j) 0 0 200 0.05],8,9,sf,60, ...
                squeeze(S.atmosphere_inputs(fv,li,:,:)),0,1,p3in,hf,L.habit_lut,L.gcorr_lut,flags,sel,ids};
            o=cell(1,8);[o{:}]=mex_matlab_mrt_P3ICE_MPH(args{:});TB(i,k,j,1)=o{1}(2);
            [o{:}]=fn(args{:});TB(i,k,j,2)=o{1}(2);
        end
    end
    fprintf('CONTROL_BACKENDS column %d/3 complete\n',i);
end
d=TB(:,:,:,2)-TB(:,:,:,1);
report=struct('candidate',candidate,'candidate_md5',p3_file_md5(fullfile(pdir,'mex',[candidate '.mexa64'])), ...
    'reference_md5',p3_file_md5(fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH.mexa64')), ...
    'prep_md5',p3_file_md5(prepfile),'freqs',freqs,'TB',TB,'difference',d,'modes',{modes}, ...
    'max_abs',max(abs(d(:))),'tolerance',0.1,'prepfile',prepfile);
[~,tag]=fileparts(tempname);report.file=fullfile(pdir,'results',['control_backend_regress_' tag '.mat']);
save(report.file,'report');
fprintf('CONTROL_BACKENDS max|dTB|=%.9f K report=%s\n',report.max_abs,report.file);
assert(all(isfinite(TB(:)))&&report.max_abs<=0.1,'P3:ControlRegression','Control-mode numerical tolerance failed');
end
