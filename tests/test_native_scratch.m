function report=test_native_scratch()
% Same frozen online MEX and all eight outputs; disk vs memory diagnostic files.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
P=load(fullfile(pdir,'data','p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat'),'P3');P=P.P3;
A=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');ap=A.atmos_param;
O=load(fullfile(pdir,'data','obschain_cache_v1.mat'));O=O.C;
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
M=load(fullfile(pdir,'data','habit_selection_map_L3.mat'));m=M.map;
F=load(fullfile(pdir,'data','fastem_5.mat'));names=fieldnames(F);f5=F.(names{1});
sel=zeros(4,11);
sel(1,:)=[1 1 m.seg2_edges(1) m.seg2_habit(1) m.seg2_habit(2) 0 0 m.seg2_fallback m.seg2_valid 0];
sel(2,:)=[0 2 m.seg4_edges(1) m.seg4_habit(1) m.seg4_edges(2) m.seg4_habit(2) m.seg4_habit(3) m.seg4_fallback m.seg4_valid m.seg4_rho_rime_thr];
fv=268;li=34;pixel=find(P.fv==fv&P.li==li,1);sf=zeros(9,3);
for k=1:9
    ang=(k-1)*10;[~,r]=calcemis(89,ang,0,1,[ap{14}(fv,li) f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
    sf(k,:)=[ang r(1) r(2)];
end
args={407,O.obs.Zen(fv,li),1,[89 0 0 200 .05],8,9,sf,60,squeeze(A.atmosphere_inputs(fv,li,:,:)), ...
    0,1,squeeze(P.p3inA(pixel,:,:)),1,L.habit_lut,L.gcorr_lut,[1 0 0 1],sel,P.seg4ids(:,pixel)};
disk=tempname(fullfile(pdir,'scratch'));mkdir(disk);ram=tempname('/dev/shm');mkdir(ram);
cwd=pwd;guard=onCleanup(@()finish(cwd,ram));
base=cell(1,8);fast=base;cd(disk);t=tic;[base{:}]=mex_matlab_mrt_P3ICE_MPH(args{:});disk_s=toc(t);
files={'dotlrt_diag.txt','dotlrt_p3habit_diag.txt'};hashes=cell(2,2);
for k=1:2,hashes{k,1}=p3_file_md5(fullfile(disk,files{k}));end
cd(ram);t=tic;[fast{:}]=mex_matlab_mrt_P3ICE_MPH(args{:});ram_s=toc(t);
for k=1:2,hashes{k,2}=p3_file_md5(fullfile(ram,files{k}));end
assert(isequaln(base,fast)&&all(strcmp(hashes(:,1),hashes(:,2))));
report=struct('passed',true,'all_eight_outputs_bitwise',true,'delta_TB_K',0, ...
    'diagnostic_files_byte_identical',true,'diagnostic_hashes',{hashes}, ...
    'disk_seconds',disk_s,'memory_seconds',ram_s,'disk_reference_dir',disk);
[~,tag]=fileparts(tempname);file=fullfile(pdir,'results',['native_scratch_' tag '.mat']);save(file,'report');
fid=fopen([file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('NATIVE_SCRATCH_PASS %s\n%s\n',file,jsonencode(report));
end
function finish(cwd,ram)
cd(cwd);if isfolder(ram),rmdir(ram,'s');end
end
