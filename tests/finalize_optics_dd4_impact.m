function report=finalize_optics_dd4_impact(work,baselinefile,name)
% Reporting only: reuse saved RT outputs after interrupted or failed summarization.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
S=load(fullfile(work,'dd4_impact_partial.mat'),'records');records=S.records;
assert(numel(records)==54&&all(arrayfun(@(r)isfield(r,'TB_HV_experiment') ...
    &&numel(r.TB_HV_experiment)==2&&all(isfinite(r.TB_HV_experiment(:))) ...
    &&isscalar(r.experiment_seconds)&&isfinite(r.experiment_seconds)&&r.experiment_seconds>0,records)));
channels={};modes={'S1','S3','MPH'};freqs=[89 164.75 166.25];
for mi=1:3
    ix=find(strcmp({records.mode},modes{mi})&[records.freq]==89);cols=vertcat(records(ix).column);
    base=zeros(size(cols,1),3,2);approx=base;
    for ci=1:size(cols,1)
        for fi=1:3
            k=find(strcmp({records.mode},modes{mi})&[records.freq]==freqs(fi)& ...
                arrayfun(@(r)isequal(r.column,cols(ci,:)),records));assert(isscalar(k));
            base(ci,fi,:)=records(k).TB_HV_reference;approx(ci,fi,:)=records(k).TB_HV_experiment;
        end
    end
    for ch=1:2
        if ch==1,b=squeeze(base(:,1,:));a=squeeze(approx(:,1,:));channel=9;
        else,b=squeeze(mean(base(:,2:3,:),2));a=squeeze(mean(approx(:,2:3,:),2));channel=23;end
        for pol=1:2
            d=a(:,pol)-b(:,pol);v=abs(d);[mx,k]=max(v);
            s=struct('mode',modes{mi},'channel',channel,'polarization',char('H'+(pol-1)*('V'-'H')), ...
                'n',numel(d),'median_abs_K',median(v),'p95_abs_K',prctile(v,95), ...
                'p99_abs_K',prctile(v,99),'max_abs_K',mx,'worst_column',cols(k,:), ...
                'signed_delta_K',d,'TB_reference_K',b(:,pol),'TB_experiment_K',a(:,pol));
            channels{end+1}=s; %#ok<AGROW>
        end
    end
end
channels=[channels{:}];
warm=~[records.cold_table];ratios=[records(warm).candidate_seconds]./[records(warm).experiment_seconds];
% These flags describe the separate exact V1 validation, not the approximation.
records=rmfield(records,{'TB_HV_candidate','delta_K','all_eight_outputs_bitwise'});
report=struct('status','awaiting_user_decision','adopted',false,'optical_dd_reference_um',2, ...
    'optical_dd_experiment_um',4,'selection_and_PSD_unchanged',true,'candidate',name, ...
    'candidate_md5',p3_file_md5(fullfile(pdir,'mex',[name '.' mexext])), ...
    'reference_report_md5',p3_file_md5(baselinefile),'records',records,'channels',channels, ...
    'scope','Six CH23-grid columns, three physics modes; channel sidebands averaged; no full-scene beam convolution or h validation', ...
    'median_warm_speedup_vs_shared_optics',median(ratios),'max_abs_channel_delta_K',max([channels.max_abs_K]));
report.file=fullfile(pdir,'results','optical_dd4_impact_20261017.mat');assert(~isfile(report.file));save(report.file,'report');
fid=fopen([report.file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('DD4_IMPACT_COMPLETE max_channel_dTB_K=%.12g speedup=%.4f report=%s\n', ...
    report.max_abs_channel_delta_K,report.median_warm_speedup_vs_shared_optics,report.file);
end
