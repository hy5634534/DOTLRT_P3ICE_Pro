function report=test_habit34_controls(file)
% Paired H/V and sideband controls through the actual 26-channel contexts.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
q=load(file,'fixture');F=q.fixture;q=load(fullfile(pdir,'tests','habit34_scene_fixture_v1.mat'),'A');A=q.A;
work=tempname(fullfile(pdir,'tests'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work); %#ok<NASGU>
modes={'S1','S3'};delta=zeros(1,2);calls=0;
for ci=1:26
    N=A.groups{ci};O=F.groups{ci};
    if strcmp(N.C.path,'HG')
        assert(strcmp(N.C.low_hash,O.C.low_hash));continue;
    end
    for i=1:N.P3.np
        t=N.tasks{i};if ~t.ok,continue;end
        assert(isequaln(t.atm,O.tasks{i}.atm));
        pin=reshape(N.P3.p3inA(min(i,size(N.P3.p3inA,1)),:,:),60,5);
        for k=1:2
            C=N.C;C.physics_mode=modes{k};D=O.C;D.physics_mode=modes{k};
            for j=1:numel(C.frs)
                x=p3_rt_native(t,pin,zeros(60,1),D,j);y=p3_rt_native(t,pin,zeros(60,1),C,j);
                delta(k)=max(delta(k),max(abs(x-y)));calls=calls+2;
            end
        end
    end
end
assert(max(delta)<=1e-8,'P3:H34ControlChannels','S1/S3 changed across channels');
report=struct('passed',true,'modes',{modes},'max_abs_HV_K',delta,'channels',1:26, ...
    'HG_already_exact_in_scene_test',true,'native_calls',calls,'workers',0,'whole_scene',false);
out=fullfile(pdir,'tests','habit34_controls_v1.json');assert(~isfile(out));fid=fopen(out,'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('H34_CONTROLS_ASSERT_PASS channels=26 columns=3 S1_max_K=%.12g S3_max_K=%.12g tolerance_K=1e-8\n',delta);
end
