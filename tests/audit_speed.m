function report=audit_speed()
% Bounded, single-process profiling; original study stays SIGSTOP-paused.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
C=jsondecode(fileread(fullfile(pdir,'logs','speed_audit_current.json')));C=p3_clone_reference(C);work=C.work;
cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);addpath(work,'-begin');
args=[{'-compatibleArrayDims','-outdir',work,'-output',C.mex_name},C.names(:)'];
if ~isfile(fullfile(work,[C.mex_name '.' mexext])),mex(args{:});end
fprintf('SPEED_AUDIT_BUILD_PASS %s\n',work);
P=load(fullfile(pdir,'data','p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat'),'P3');P=P.P3;
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));S=P.SEL;
report=struct('work',work,'study_remains_paused',true,'native_labels',{C.labels}, ...
    'native_source','private timing-only copies of accepted V4');
ef=S.flag_fallback==0;p90=prctile(abs(S.choice_r_s4a(ef)-1),90);
t=tic;
vec=ef & (abs(S.choice_r_s4a-1)>=p90 | abs(S.min_M_rho_psd_s4a-.5)<.05 | ...
    (S.M2_M_rho_psd_s4a-S.min_M_rho_psd_s4a)./max(S.min_M_rho_psd_s4a,1e-30)<.05);
report.vector_flag_seconds=toc(t);report.n_selection_rows=height(S);report.n_flagged_final=nnz(vec);
n=min(1000,height(S));t=tic;slow=false(n,1);
for r=1:n
    if S.flag_fallback(r)~=0,continue;end
    slow(r)=abs(S.choice_r_s4a(r)-1)>=p90 || abs(S.min_M_rho_psd_s4a(r)-.5)<.05 || ...
        (S.M2_M_rho_psd_s4a(r)-S.min_M_rho_psd_s4a(r))/max(S.min_M_rho_psd_s4a(r),1e-30)<.05;
end
report.scalar_flag_1000_seconds=toc(t);assert(isequal(slow,vec(1:n)));
fprintf('SPEED_AUDIT_FLAGS n=%d flagged=%d scalar1000=%.4fs vector_all=%.4fs\n',height(S),nnz(vec),report.scalar_flag_1000_seconds,report.vector_flag_seconds);
eligible=find(vec);idx=eligible(unique(round(linspace(1,numel(eligible),18))));
dds=[.5e-6 2e-6 4e-6 8e-6];base=cell(numel(idx),4);cached=cell(size(base));tb=zeros(numel(idx),4);tc=tb;
% Warm reusable habit mass grids separately from steady-state measurements.
for j=1:4,select_one(idx(1),dds(j),@speed_cached_selector);end
for i=1:numel(idx)
    for j=1:4
        t=tic;base{i,j}=select_one(idx(i),dds(j),@p3_seg4_select_layer);tb(i,j)=toc(t);
        t=tic;cached{i,j}=select_one(idx(i),dds(j),@speed_cached_selector);tc(i,j)=toc(t);
    end
end
report.selector_dd_m=dds;report.selector_baseline_seconds=tb;report.selector_cached_seconds=tc;
report.selector_sample_rows=idx;report.selector_cached_bitwise=isequaln(base,cached);
report.selector_median_speedup=median(tb)./median(tc);
for j=1:4
    flips=0;
    for i=1:numel(idx),flips=flips+~isequaln(base{i,1}{1},base{i,j}{1});end
    report.selector_choice_changes_vs_fine(j)=flips;
end
fprintf('SPEED_AUDIT_SELECTOR exact=%d baseline_med_s=%s cached_med_s=%s speedup=%s flips_vs_fine=%s\n', ...
    report.selector_cached_bitwise,mat2str(median(tb),5),mat2str(median(tc),5),mat2str(report.selector_median_speedup,5),mat2str(report.selector_choice_changes_vs_fine));
save(fullfile(work,'selector_audit_report.mat'),'report');
profile clear;profile on;
for i=1:min(6,numel(idx)),select_one(idx(i),dds(1),@p3_seg4_select_layer);end
profile off;info=profile('info');save(fullfile(work,'selector_profile.mat'),'info');
[~,ord]=sort([info.FunctionTable.TotalTime],'descend');
for k=ord(1:min(8,numel(ord)))
    fprintf('SPEED_AUDIT_MPROFILE %s %.5fs %d calls\n',info.FunctionTable(k).FunctionName,info.FunctionTable(k).TotalTime,info.FunctionTable(k).NumCalls);
end
% Same exact 3 control columns, one frequency; no new accuracy tolerance.
Q=load(fullfile(pdir,'data','p3_main_mph_prep_g2_f804f54e8a22fbf532ba286704b451b6.mat'),'P3');Q=Q.P3;
A=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');ap=A.atmos_param;
O=load(fullfile(pdir,'data','obschain_cache_v1.mat'));O=O.C;
F=load(fullfile(pdir,'data','fastem_5.mat'));nn=fieldnames(F);f5=F.(nn{1});
M=load(fullfile(pdir,'data','habit_selection_map_L3.mat'));m=M.map;
sel=zeros(4,11);sel(1,:)=[1 1 m.seg2_edges(1) m.seg2_habit(1) m.seg2_habit(2) 0 0 m.seg2_fallback m.seg2_valid 0];
sel(2,:)=[0 2 m.seg4_edges(1) m.seg4_habit(1) m.seg4_edges(2) m.seg4_habit(2) m.seg4_habit(3) m.seg4_fallback m.seg4_valid m.seg4_rho_rime_thr];
E=load(fullfile(pdir,'results','control_backend_regress_tp6b5145be_e5ed_4644_8932_6f5d96e352c5.mat'),'report');expected=E.report.TB;
fn=str2func(C.mex_name);modes={'S1','S3','MPH'};measurements={};
% First call includes cold table creation. Repeated calls measure steady-state.
for rep=1:2
 for col=1:3
  fv=Q.fv(col);li=Q.li(col);sf=zeros(9,3);
  for a=1:9
   ang=(a-1)*10;[~,refl]=calcemis(89,ang,0,1,[ap{14}(fv,li) f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
   sf(a,:)=[ang refl(1) refl(2)];
  end
  for mode=1:3
   hf=1;flags=[1 0 0 1];if mode==1,hf=0;flags=[0 0 0 0];elseif mode==2,flags=[1 0 0 0];end
   out=cell(1,8);t=tic;
   [out{:}]=fn(407,O.obs.Zen(fv,li),1,[89 0 0 200 .05],8,9,sf,60, ...
       squeeze(A.atmosphere_inputs(fv,li,:,:)),0,1,squeeze(Q.p3inA(col,:,:)),hf,L.habit_lut,L.gcorr_lut,flags,sel,Q.seg4ids(:,col));
   wall=toc(t);d=out{1}(2)-expected(col,mode,1,2);
   assert(d==0,'Timing instrumentation changed V brightness');
   fid=fopen('speed_audit.txt');timing=textscan(fid,'%s %f %f');fclose(fid);
   rec=struct('column',[fv li],'mode',modes{mode},'repeat',rep,'wall_seconds',wall,'TB_V',out{1}(2), ...
       'delta_vs_accepted_V4_K',d,'seconds',timing{2}','calls',timing{3}');
   measurements{end+1}=rec; %#ok<AGROW>
   save(fullfile(work,'native_partial.mat'),'measurements');
   fprintf('SPEED_AUDIT_NATIVE %s col%d rep%d wall=%.4f stages=%s\n',modes{mode},col,rep,wall,mat2str(timing{2}',6));
  end
 end
end
report.native=[measurements{:}];report.native_bitwise=true;
file=fullfile(work,'speed_audit_report.mat');save(file,'report');
fid=fopen(fullfile(work,'speed_audit_report.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SPEED_AUDIT_COMPLETE %s\n',file);

 function out=select_one(row,dd,selector)
  pixel_index=find(P.fv==S.fov(row)&P.li==S.line(row),1);lv=S.level(row)+1;out=cell(1,10);
  [out{:}]=selector(S.Frime(row),S.rho_rime(row),P.p3inA(pixel_index,lv,1),P.p3inA(pixel_index,lv,2),P.p3inA(pixel_index,lv,3), ...
      L.habit_lut,L.meta,.5,.5,1e-6,dd);
 end
end
