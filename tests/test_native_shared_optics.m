function report=test_native_shared_optics(candidate)
% Exact comparison to accepted V4, including both polarizations and all MEX outputs.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
assert(strcmp(p3_file_md5(fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_MPH_LUT_V4.mexa64')), ...
    'd97bdacb5682584265a0c7202167f5e2'));
if nargin<1,candidate='mex_matlab_mrt_P3ICE_MPH_FAST_V1';end
if ~isfile(fullfile(pdir,'mex',[candidate '.' mexext])),build_p3_fast_mex(candidate);end
P=load(fullfile(pdir,'data','p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat'),'P3');P=P.P3;
A=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');ap=A.atmos_param;
O=load(fullfile(pdir,'data','obschain_cache_v1.mat'));O=O.C;
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
M=load(fullfile(pdir,'data','habit_selection_map_L3.mat'));m=M.map;
F=load(fullfile(pdir,'data','fastem_5.mat'));names=fieldnames(F);f5=F.(names{1});
sel=zeros(4,11);
sel(1,:)=[1 1 m.seg2_edges(1) m.seg2_habit(1) m.seg2_habit(2) 0 0 m.seg2_fallback m.seg2_valid 0];
sel(2,:)=[0 2 m.seg4_edges(1) m.seg4_habit(1) m.seg4_edges(2) m.seg4_habit(2) m.seg4_habit(3) m.seg4_fallback m.seg4_valid m.seg4_rho_rime_thr];
cols=[268 34;260 34;272 36;1 34;100 50;400 50];freqs=[89 164.75 166.25];
modes={'S1','S3','MPH'};fn=str2func(candidate);
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);
records={};all_equal=true;max_delta=0;
for fi=1:numel(freqs)
 for ci=1:size(cols,1)
  fv=cols(ci,1);li=cols(ci,2);pixel=find(P.fv==fv&P.li==li,1);assert(~isempty(pixel));
  sf=zeros(9,3);
  for k=1:9
   ang=(k-1)*10;[~,r]=calcemis(freqs(fi),ang,0,1,[ap{14}(fv,li) f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
   sf(k,:)=[ang r(1) r(2)];
  end
  for mi=1:3
   hf=1;flags=[1 0 0 1];if mi==1,hf=0;flags=zeros(1,4);elseif mi==2,flags=[1 0 0 0];end
   args={407,O.obs.Zen(fv,li),1,[freqs(fi) 0 0 200 .05],8,9,sf,60,squeeze(A.atmosphere_inputs(fv,li,:,:)), ...
       0,1,squeeze(P.p3inA(pixel,:,:)),hf,L.habit_lut,L.gcorr_lut,flags,sel,P.seg4ids(:,pixel)};
   baseline=cell(1,8);fast=baseline;
   t=tic;[baseline{:}]=mex_matlab_mrt_P3ICE_MPH_LUT_V4(args{:});bt=toc(t);
   t=tic;[fast{:}]=fn(args{:});ft=toc(t);
   same=isequaln(baseline,fast);all_equal=all_equal&&same;
   delta=fast{1}(:)-baseline{1}(:);max_delta=max(max_delta,max(abs(delta)));
   rec=struct('column',[fv li],'freq',freqs(fi),'mode',modes{mi},'TB_HV_reference',baseline{1}, ...
       'TB_HV_candidate',fast{1},'delta_K',delta,'all_eight_outputs_bitwise',same, ...
       'reference_seconds',bt,'candidate_seconds',ft,'cold_table',ci==1&&mi==1);
   records{end+1}=rec; %#ok<AGROW>
   save(fullfile(work,'native_shared_partial.mat'),'records');
   fprintf('SHARED_OPTICS freq=%g col=%d/%d mode=%s exact=%d dTB=%s time=%.4f/%.4fs\n', ...
       freqs(fi),ci,size(cols,1),modes{mi},same,mat2str(delta',12),bt,ft);
  end
 end
end
% A passband with >1 frequency must keep the unoptimized path.
% get_instr_spec expects IF offsets and bandwidth in MHz.
args{3}=1;args{4}=[165.5 750 0 200 .05];
baseline=cell(1,8);fast=baseline;
[baseline{:}]=mex_matlab_mrt_P3ICE_MPH_LUT_V4(args{:});[fast{:}]=fn(args{:});
multi_equal=isequaln(baseline,fast);
report=struct('passed',all_equal&&multi_equal&&max_delta==0,'candidate',candidate, ...
    'candidate_md5',p3_file_md5(fullfile(pdir,'mex',[candidate '.' mexext])), ...
    'reference_md5','d97bdacb5682584265a0c7202167f5e2','records',[records{:}], ...
    'n_cases',numel(records),'max_abs_delta_K',max_delta,'all_eight_outputs_bitwise',all_equal, ...
    'multifrequency_bitwise',multi_equal,'multifrequency_instrspec',args{4},'work',work);
warm=~[report.records.cold_table];report.warm_median_speedup=median( ...
    [report.records(warm).reference_seconds]./[report.records(warm).candidate_seconds]);
report.file=fullfile(pdir,'results',['native_shared_' candidate '.mat']);
assert(~isfile(report.file),'P3:ExistingReport','Use a new candidate name');save(report.file,'report');
fid=fopen([report.file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SHARED_OPTICS_COMPLETE passed=%d max_dTB=%.12g speedup=%.4f report=%s\n', ...
    report.passed,max_delta,report.warm_median_speedup,report.file);
assert(report.passed,'P3:SharedOpticsChanged','Shared optics changed outputs; do not accept candidate');
end
