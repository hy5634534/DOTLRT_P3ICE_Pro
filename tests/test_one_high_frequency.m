function report=test_one_high_frequency(freq,outdir)
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
maxNumCompThreads(1);
file=fullfile(outdir,sprintf('freq_%.7f.mat',freq));
fast='mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1';online='mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1';
fast_md5=p3_file_md5(fullfile(pdir,'mex',[fast '.mexa64']));
online_md5=p3_file_md5(fullfile(pdir,'mex',[online '.mexa64']));
bank_md5=p3_file_md5(fullfile(pdir,'data','habit_lut_allfreq_v1.mat'));
if isfile(file)
    Q=load(file,'report');report=Q.report;
    assert(strcmp(report.fast_md5,fast_md5)&&strcmp(report.online_md5,online_md5)&&strcmp(report.bank_md5,bank_md5));
    return;
end
F=all_frequency_fixture();
if any(abs(freq-[89 164.75 166.25])<1e-9)
    lut=F.L4.habit_lut;gc=F.L4.gcorr_lut;legacy=true;
else
    [lut,gc]=p3_lut_at_frequency(F.bank,freq);legacy=false;
end
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);
modes={'S1','S3','MPH'};records={};delta=[];
for k=1:4
    fv=F.columns(k,1);li=F.columns(k,2);ap=F.ap;
    sf=zeros(9,3);
    for j=1:9
        ang=(j-1)*10;[~,r]=calcemis(freq,ang,0,1,[ap{14}(fv,li) F.f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
        sf(j,:)=[ang r(1) r(2)];
    end
    for m=1:3
        hf=1;flags=[1 0 0 1];if m==1,hf=0;flags=zeros(1,4);elseif m==2,flags=[1 0 0 0];end
        args={407,F.observation.obs.Zen(fv,li),1,[freq 0 0 200 .05],8,9,sf,60,F.atmosphere{k}, ...
            0,1,F.p3in{k},hf,lut,gc,flags,F.sel,F.ids{k}};
        a=cell(1,8);b=a;f=str2func(fast);g=str2func(online);
        t=tic;[a{:}]=f(args{:});fast_seconds=toc(t);
        t=tic;[b{:}]=g(args{:});online_seconds=toc(t);
        assert(all(isfinite([a{1}(:);b{1}(:)])));
        d=a{1}-b{1};delta=[delta;d(:)]; %#ok<AGROW>
        records{end+1}=struct('column',[fv li],'mode',modes{m},'fast_HV',a{1},'online_HV',b{1}, ...
            'delta_K',d,'fast_seconds',fast_seconds,'online_seconds',online_seconds); %#ok<AGROW>
        save(fullfile(work,'partial.mat'),'records');
        fprintf('ALL_HIGH_NATIVE freq=%.7f column=%d/%d mode=%s max_delta_K=%.9g\n',freq,k,4,modes{m},max(abs(d)));
    end
end
Q=load(fullfile(pdir,'results','p3_softmie_lut_ref.mat'),'ref');tol=Q.ref.tols;
maxd=max(abs(delta));med=median(abs(delta));
report=struct('freq',freq,'passed',true,'n_cases',12,'legacy_approved_optics',legacy, ...
    'max_abs_K',maxd,'median_abs_K',med,'tolerances',tol, ...
    'lookup_accepted',maxd<=tol.maxTB&&med<=tol.medTB, ...
    'fast_md5',fast_md5,'online_md5',online_md5,'bank_md5',bank_md5,'records',[records{:}],'work',work);
save(file,'report');
fprintf('ALL_HIGH_FREQUENCY_PASS %.7f max=%.9g median=%.9g lookup=%d\n',freq,maxd,med,report.lookup_accepted);
end
