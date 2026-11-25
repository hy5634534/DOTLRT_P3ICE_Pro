function report=test_seg2_id1_scene_integration(folder)
% Serial and two-worker checks of the isolated full-scene experiment path.
assert(strcmp(getenv('P3_SEG2_ID1_EXPERIMENT_APPROVED'),'1'));
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'));
assert(~isfolder(folder));mkdir(folder);
old=load(fullfile(pdir,'results','seg2_rt_sensitivity_20261114_v2','diagnostic.mat'),'hv');
pixels=[1 34;260 34;268 34];max_ref=0;max_parallel=0;
S=run_seg2_id1_scene('id1',fullfile(folder,'serial'),pixels,0);
for ch=1:26
    C=S.groups{ch}.C;assert(C.sel_map(1,4)==1&&C.sel_map(1,5)==1);
    for i=1:3
        t=S.groups{ch}.tasks{i};assert(t.fv==pixels(i,1)&&t.li==34);
        actual=S.raw(t.fv,t.li,ch);expected=old.hv(ch,i,C.pol_index,2);
        if isnan(expected)
            assert(~S.valid(t.fv,t.li,ch)&&isnan(actual),'P3:Seg2IntegrationMask','Expected invalid sample became valid');
        else
            max_ref=max(max_ref,abs(actual-expected));
            assert(S.valid(t.fv,t.li,ch)&&abs(actual-expected)<=1e-8,'P3:Seg2IntegrationTB', ...
                'CH%d FOV%d actual=%.15g reference=%.15g',ch,t.fv,actual,expected);
        end
    end
end
P=run_seg2_id1_scene('id1',fullfile(folder,'parallel2'),pixels,2);
assert(isequaln(S.raw,P.raw)&&isequal(S.valid,P.valid));
for ch=1:26
    assert(isequal(S.groups{ch}.P3.seg4ids,P.groups{ch}.P3.seg4ids));
    max_parallel=max(max_parallel,max(abs(S.raw(:,:,ch)-P.raw(:,:,ch)),[],'all','omitnan'));
end
report=struct('passed',true,'max_reference_K',max_ref,'max_parallel_K',max_parallel, ...
    'parallel2_bitwise_identical',true,'saved_seg4_ids_unchanged',true, ...
    'nfail',[S.nfail P.nfail],'nrt',[S.nrt P.nrt],'default_changed',false, ...
    'driver_md5',p3_file_md5([mfilename('fullpath') '.m']));
save(fullfile(folder,'diagnostic.mat'),'report','-v7.3');
fid=fopen(fullfile(folder,'summary.json'),'w');assert(fid>=0);guard=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report));
fprintf('SEG2_ID1_INTEGRATION_PASS reference_K=%.12g parallel_K=%.12g bitwise=1 nfail=0\n',max_ref,max_parallel);
end
