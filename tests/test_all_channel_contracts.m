function report=test_all_channel_contracts()
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
original=fullfile(fileparts(pdir),'DOTLRT_forward_model');addpath(original,'-end');
assert(strcmp(which('mex_matlab_mrt_Ver2'),fullfile(original,'mex_matlab_mrt_Ver2.mexa64')));
C=p3_all_channel_routes(1:26);assert(numel(C)==26);
assert(isequal(find(strcmp({C.path},'HG')),[1:8 11:18]));
assert(isequal(find(strcmp({C.path},'MPH')),[9 10 19:26]));
assert(isequal([C.pol_index],[repmat([2 1],1,9) repmat(2,1,8)]));
assert(isequal([C.grp],[ones(1,10) 2*ones(1,16)]));
assert(isequal([C.obsidx],[1:10 1:16])&&all(cellfun(@isempty,{C.skip_sb})));
assert(max(abs(C(26).freqs-[176.31 190.31]))<1e-10);
for bad={[],NaN,Inf,0,27,[9 9],1.1}
    rejected=false;try,p3_all_channel_routes(bad{1});catch,rejected=true;end;assert(rejected);
end
F=all_frequency_fixture();
for f=F.bank.freqs5/1e9
    [lut,g]=p3_lut_at_frequency(F.bank,f);
    assert(isequaln(lut(:,1:2,:),F.L4.habit_lut(:,1:2,:)));
    for j=2:5
        assert(isequaln(lut(:,3:11,:),lut(:,2+(j-1)*9+(1:9),:)));
        assert(isequaln(g(:,1:3,:),g(:,(j-1)*3+(1:3),:)));
    end
end
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);
records={};freqs=[10 18.7 23.8 36.5 50.3 52.61 53.24 53.75];
for k=1:2
    fv=F.columns(k,1);li=F.columns(k,2);ap=F.ap;
    for freq=freqs
        sf=zeros(9,3);
        for j=1:9
            ang=(j-1)*10;[~,r]=calcemis(freq,ang,0,1,[ap{14}(fv,li) F.f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
            sf(j,:)=[ang r(1) r(2)];
        end
        spec=[freq 0 0 200 .05];zen=F.observation.obs.Zen(fv,li);atm=F.atmosphere{k};
        a=cell(1,8);[a{:}]=mex_matlab_mrt_Ver2(407,zen,1,spec,8,9,sf,60,atm,0);
        b=p3_low_hg_rt(407,zen,spec,8,9,sf,60,atm);
        assert(isequaln(a,b),'P3:HGChanged','Low HG differs from original phase_matrix=0');
        records{end+1}=struct('column',[fv li],'freq',freq,'TB_HV',b{1}, ...
            'all_eight_outputs_bitwise',true,'delta_K',0); %#ok<AGROW>
    end
end
raw=reshape(240+(1:31*17)/100,31,17);obs=raw+2;valid=true(size(raw));
for ch=1:26
    [tb,vm,~,~,bm]=p3_finalize_all_channel(250+zeros(31,17),obs,valid,ch,true);
    assert(all(vm(:))&&max(abs(tb(:)-250))<1e-10&&bm.applied);
end
for ch=[9 23 26]
    a=cell(1,5);b=a;[a{:}]=p3_finalize_channel(raw,obs,valid,ch,true);
    [b{:}]=p3_finalize_all_channel(raw,obs,valid,ch,true);assert(isequaln(a,b));
end
report=struct('passed',true,'n_low_frequency_cases',numel(records),'HG_phase_matrix',0, ...
    'low_all_eight_outputs_bitwise',true,'max_low_HV_delta_K',0,'routes',C, ...
    'records',[records{:}],'all_26_beam_routes_checked',true,'legacy_beam_bitwise',true, ...
    'original_HG_md5',p3_file_md5(fullfile(original,'mex_matlab_mrt_Ver2.mexa64')));
file=fullfile(pdir,'results','all_channel_contracts_v1.mat');assert(~isfile(file));save(file,'report');
fid=fopen([file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('ALL_CHANNEL_CONTRACTS_PASS low_cases=%d max_low_delta_K=0 routes=26 beams=26\n',numel(records));
end
