function report=test_rt_optimization_pilot(file)
% Reject wrong output/stream APIs safely; exercise strong columns before broad tests.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
q=load(file,'fixture');F=q.fixture;
policies={p3_rt_optimization_policy(pdir,'tb_only_dd4'),p3_rt_optimization_policy(pdir,'tb_only_dd8')};
for k=1:2
    fn=str2func(policies{k}.kernel);bad=repmat({0},1,18);o=cell(1,8);rejected=false;
    try,[o{:}]=fn(bad{:});catch e,rejected=contains(e.message,'one H/V output');end
    assert(rejected,'P3:RTOutputAPI','Eight outputs must be rejected before input access');
end
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
exact=0;records={};
for ch=[9 26]
    ci=find(cellfun(@(x)x.C.ch,F.groups)==ch);G=F.groups{ci};
    for i=2:3
        t=G.tasks{i};pin=reshape(G.P3.p3inA(i,:,:),60,5);ids=G.P3.seg4ids(:,i);C=G.C;j=numel(C.frs);
        ref=p3_rt_native(t,pin,ids,C,j);
        for v=1:2
            for ns=[8 6 4]
                D=C;D.ns=ns;D.frequency_backend{j}=policies{v}.kernel;
                x=p3_rt_native(t,pin,ids,D,j);delta=max(abs(x-ref));
                records{end+1}=struct('channel',ch,'pixel',[t.fv t.li],'streams',ns, ...
                    'optical_dd_um',policies{v}.optical_dd_um,'max_abs_HV_K',delta); %#ok<AGROW>
                if v==1&&ns==8,exact=max(exact,delta);assert(delta<=1e-8,'P3:RTForwardChanged','TBONLY forward mismatch');end
            end
        end
        D.ns=5;rejected=false;
        try,p3_rt_native(t,pin,ids,D,j);catch e,rejected=contains(e.message,'supported streams');end
        assert(rejected,'P3:RTStreamAPI','Invalid streams must not enter Fortran solver');
    end
end
report=struct('passed',true,'fixture',file,'max_exact_HV_K',exact,'records',[records{:}], ...
    'wrong_outputs_rejected',true,'wrong_streams_rejected',true,'workers',0,'whole_scene',false);
[~,tag]=fileparts(tempname);target=fullfile(pdir,'results',['rt_optimization_pilot_' tag '.json']);
fid=fopen(target,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report)); %#ok<NASGU>
fprintf('RT_PILOT_ASSERT_PASS max_exact_HV_K=%.12g <=1e-8 streams=8,6,4 dd_um=4,8 wrong_output_guard=1 wrong_stream_guard=1 workers=0 report=%s\n',exact,target);
end
