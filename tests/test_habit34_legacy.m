function report=test_habit34_legacy(file,padded)
% Replay the captured nine-habit production inputs through expanded kernels.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
q=load(file,'fixture');F=q.fixture;
if nargin<2,padded=false;end
work=tempname(fullfile(pdir,'scratch'));mkdir(work);old=pwd;g=onCleanup(@()cd(old));cd(work); %#ok<NASGU>
maxdelta=0;calls=0;
for ci=1:numel(F.groups)
    G=F.groups{ci};C=G.C;
    if strcmp(C.path,'MPH')
        C.frequency_backend(:)={'mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_V1'};
        if padded
            for j=1:numel(C.frs)
                C.frequency_lut{j}(200,47,9)=0;C.frequency_gcorr{j}(200,15,9)=0;
            end
        end
    end
    for i=1:G.P3.np
        t=G.tasks{i};if ~t.ok,continue;end
        pin=reshape(G.P3.p3inA(min(i,size(G.P3.p3inA,1)),:,:),60,5);
        ids=G.P3.seg4ids(:,min(i,size(G.P3.seg4ids,2)));
        sb=zeros(1,numel(C.frs));
        for j=1:numel(C.frs)
            x=p3_rt_native(t,pin,ids,C,j);sb(j)=x(C.pol_index);calls=calls+1;
        end
        value=mean(sb);expected=F.tb(t.fv,t.li,C.ch);
        maxdelta=max(maxdelta,abs(value-expected));
    end
end
assert(maxdelta<=1e-8,'P3:H34Legacy','Expanded implementation changed nine-habit TB: %.12g K',maxdelta);
report=struct('passed',true,'max_abs_K',maxdelta,'native_calls',calls,'workers',0,'whole_scene',false,'padded_to_200',padded);
if padded,name='habit34_legacy_200bin_v1.json';else,name='habit34_legacy_v1.json';end
out=fullfile(pdir,'tests',name);assert(~isfile(out));
fid=fopen(out,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('H34_LEGACY_ASSERT_PASS channels=26 columns=3 max_abs_K=%.12g tolerance_K=1e-8 workers=0\n',maxdelta);
end
