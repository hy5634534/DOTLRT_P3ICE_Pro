function report=profile_prep_stages_diag()
% Diagnostic only: three existing S2 columns; never call a production entry,
% create workers, run RT, alter inputs, or change a numerical option in production.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'));
source_names={'archive/retired_entrypoints_20261018T112057Z/DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m', ...
    'functions/P3_PSD_reconstruct.m','functions/p3_seg4_select_col_cached.m', ...
    'functions/p3_seg4_select_layer_cached.m'};
source_hashes=cell(numel(source_names),2);
for j=1:numel(source_names)
    source_hashes(j,:)={source_names{j},p3_file_md5(fullfile(pdir,source_names{j}))};
end
Q=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param');
A=load(fullfile(pdir,'data','p3_psd_branch_audit.mat'),'tab');
L=load(fullfile(pdir,'data','habit_lut_L4.mat'),'habit_lut','meta');
cols=[268 34;260 34;1 34];tasks=cell(3,1);
for i=1:3
    fv=cols(i,1);li=cols(i,2);ap=Q.atmos_param;
    tasks{i}=struct('fv',fv,'li',li,'T59',squeeze(Q.atmosphere_inputs(fv,li,2:60,3)), ...
        'p59',squeeze(Q.atmosphere_inputs(fv,li,2:60,2))*100, ...
        'q59',bm(ap{7}(fv,li,:)),'N59',bm(ap{9}(fv,li,:)), ...
        'qr59',bm(ap{10}(fv,li,:)),'br59',bm(ap{22}(fv,li,:)), ...
        'qv59',bm(ap{5}(fv,li,:)));
end
clear Q ap;
records={};rowsets=cell(3,1);
% First pass warms the original persistent cache; then two steady passes.
for pass=1:3
    for i=1:3
        t=tasks{i};clock=tic;
        r=psd(t,A.tab,false);psd_seconds=toc(clock);
        clock=tic;pin=pack(r);pack_seconds=toc(clock);
        clock=tic;B=p3_seg4_select_col_cached(t.fv,t.li,pin,L.habit_lut,L.meta,.5,.5,1e-6);
        selection_seconds=toc(clock);
        clock=tic;sr=rows_from_table(t,B);rows_seconds=toc(clock);rowsets{i}=sr;
        records{end+1}=struct('pass',pass,'column',[t.fv t.li], ...
            'active_ice_layers',nnz(r.ok),'selected_rows',height(B), ...
            'psd_seconds',psd_seconds,'pack_seconds',pack_seconds, ...
            'selection_seconds',selection_seconds,'table_to_rows_seconds',rows_seconds); %#ok<AGROW>
    end
end
% Separate existing PSD diagnostic cost from the currently disabled numeric checks.
clock=tic;checked=psd(tasks{1},A.tab,true);numeric_check_seconds=toc(clock);
fast=psd(tasks{1},A.tab,false);
assert(isequaln(pack(checked),pack(fast)),'P3:DiagnosticInputChanged','Diagnostic toggle changed RT inputs');
% MATLAB profiler attribution on the unchanged production numerical calls.
profile clear;profile on;
for i=1:3
    t=tasks{i};r=psd(t,A.tab,false);pin=pack(r);
    B=p3_seg4_select_col_cached(t.fv,t.li,pin,L.habit_lut,L.meta,.5,.5,1e-6);
    sr=rows_from_table(t,B); %#ok<NASGU>
end
profile off;pr=profile('info');F=pr.FunctionTable;
[~,order]=sort([F.TotalTime],'descend');order=order(1:min(20,numel(order)));
top=cell(numel(order),1);
for i=1:numel(order)
    f=F(order(i));top{i}=struct('name',f.FunctionName,'file',f.FileName, ...
        'calls',f.NumCalls,'inclusive_seconds',f.TotalTime, ...
        'executed_lines',f.ExecutedLines);
end
% Metadata microbenchmark ONLY. It models repeated concatenation after the
% "PSD+selection complete" message, without reconstructing any extra columns.
ix=find(cellfun(@(s)size(s,1)>=5,rowsets),1);assert(~isempty(ix));
template=[num2cell(19*ones(5,1)) rowsets{ix}(1:5,:)];
growth={};
for prefix_rows=[0 10000]
    for blocks=[100 300 1000 3000]
        base=repmat(template,ceil(prefix_rows/5),1);base=base(1:prefix_rows,:);
        clock=tic;selrows=base;
        for k=1:blocks
            selrows=[selrows;template]; %#ok<AGROW>
        end
        elapsed=toc(clock);
        assert(size(selrows,1)==prefix_rows+5*blocks);
        growth{end+1}=struct('prefix_rows',prefix_rows,'appended_blocks',blocks, ...
            'rows_per_block',5,'final_rows',size(selrows,1),'seconds',elapsed); %#ok<AGROW>
        if elapsed>5,break;end
    end
end
for j=1:numel(source_names)
    assert(strcmp(source_hashes{j,2},p3_file_md5(fullfile(pdir,source_names{j}))), ...
        'P3:SourceChangedDuringProfile','Source changed during profiling');
end
report=struct('status','diagnosis_only','source_hashes',{source_hashes}, ...
    'n_columns',3,'workers_started',0,'RT_calls',0,'production_code_modified',false, ...
    'records',[records{:}],'numeric_checks_enabled_one_strong_column_seconds',numeric_check_seconds, ...
    'numeric_check_toggle_RT_inputs_bitwise',true,'profiler_top',{[top{:}]}, ...
    'metadata_growth',[growth{:}], ...
    'scope','S2 sample is deliberately strong ice plus clear sky, not a random full-scene sample; synthetic growth tests model metadata only; no full-run wall-time attribution');
[~,tag]=fileparts(tempname);file=fullfile(pdir,'results',['prep_stage_diagnosis_' tag '.json']);
assert(~isfile(file));fid=fopen(file,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(report));clear g;
fprintf('PREP_DIAG_ASSERT_PASS columns=3 workers=0 RT_calls=0 production_unchanged=1 report=%s\n',file);
end
function r=psd(t,tab,checks)
r=P3_PSD_reconstruct(t.q59,t.N59,t.qr59,t.br59,t.T59,t.p59,t.qv59, ...
    zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab, ...
    struct('check_numeric_integrals',checks),NaN(59,1));
end
function pin=pack(r)
pin=zeros(60,5);k=find(r.ok);
pin(k+1,1)=r.mu(k);pin(k+1,2)=r.lam(k);pin(k+1,3)=r.n0_mass(k).*r.rho_dry(k);
pin(k+1,4)=r.Frime(k);pin(k+1,5)=r.rho_rime(k);
end
function sr=rows_from_table(t,B)
sr=cell(height(B),13);
for k=1:height(B)
    sr(k,:)={t.fv,t.li,B.level(k),B.Frime(k),B.rho_rime(k),B.choice_habit(k),B.choice_r_s4a(k), ...
        B.choice_cov_s4a(k),B.flag_fallback(k),B.min_M_rho_psd_s4a(k),B.M2_M_rho_psd_s4a(k), ...
        B.Mall_s4a_kgm3(k),B.dhi_m(k)};
end
end
function y=bm(x)
x=x(:);y=x;y(2:end)=.5*(x(1:end-1)+x(2:end));
end
