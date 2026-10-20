function report=test_speed123_frequency(freq)
% Cold build + exact old/new 8-output comparison at all control columns/modes.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
maxNumCompThreads(1);F=all_frequency_fixture();
name='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1';
md5=p3_file_md5(fullfile(pdir,'mex',[name '.mexa64']));
root=fullfile(pdir,'scratch','softmie_tables_v1',md5);if ~isfolder(root),mkdir(root);end
setenv('P3_SOFTMIE_CACHE_DIR',root);
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);
if freq==89,lut=F.L4.habit_lut;gc=F.L4.gcorr_lut;
else,[lut,gc]=p3_lut_at_frequency(F.bank,freq);end
modes={'S1','S3','MPH'};records={};outputs=cell(4,3);args_all=cell(4,3);
f=str2func(name);
for k=1:4
    fv=F.columns(k,1);li=F.columns(k,2);ap=F.ap;sf=zeros(9,3);
    for a=1:9
        ang=(a-1)*10;[~,r]=calcemis(freq,ang,0,1,[ap{14}(fv,li) F.f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
        sf(a,:)=[ang r(1) r(2)];
    end
    for m=1:3
        hf=1;flags=[1 0 0 1];if m==1,hf=0;flags=zeros(1,4);elseif m==2,flags=[1 0 0 0];end
        args={407,F.observation.obs.Zen(fv,li),1,[freq 0 0 200 .05],8,9,sf,60,F.atmosphere{k}, ...
            0,1,F.p3in{k},hf,lut,gc,flags,F.sel,F.ids{k}};
        a=cell(1,8);b=a;t=tic;[a{:}]=f(args{:});seconds=toc(t);
        t=tic;[b{:}]=mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1(args{:});old_seconds=toc(t);
        assert(isequaln(a,b),'P3:NativeDiskMismatch','All 8 outputs differ freq=%g mode=%s column=%d',freq,modes{m},k);
        outputs{k,m}=a;args_all{k,m}=args;
        records{end+1}=struct('column',F.columns(k,:),'mode',modes{m},'max_abs_K',max(abs(a{1}-b{1})), ...
            'new_seconds',seconds,'old_seconds',old_seconds,'all_eight_outputs_bitwise',true); %#ok<AGROW>
    end
end
% A newly loaded native module must read the disk file, not SAVE memory.
clear f;eval(['clear ' name]);f=str2func(name);a=cell(1,8);t=tic;
reload_args=args_all{1,1};[a{:}]=f(reload_args{:});reload_seconds=toc(t);
assert(isequaln(a,outputs{1,1}),'P3:NativeDiskReloadMismatch','Disk read changed outputs');
report=struct('passed',true,'freq',freq,'n_cases',12,'mex_md5',md5, ...
    'all_eight_outputs_bitwise',true,'records',[records{:}],'disk_reload_seconds',reload_seconds,'table_root',root);
folder=fullfile(pdir,'results','speed123_native_parts_v1');if ~isfolder(folder),mkdir(folder);end
file=fullfile(folder,sprintf('freq_%.7f.json',freq));assert(~isfile(file));
fid=fopen(file,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SPEED123_NATIVE_FREQUENCY_PASS freq=%g cases=12 max_delta_K=0 disk_reload_seconds=%.3f\n',freq,reload_seconds);
end
