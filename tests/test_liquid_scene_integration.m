function report=test_liquid_scene_integration(folder)
% Serial 26-channel replay, then two-worker representative-frequency equality.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'tests'));
assert(~isfolder(folder));mkdir(folder);
prior=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F','hv');
pixels=[1 34;260 34;268 34];modes={'control','rain','cloud'};records=cell(1,3);
for v=1:3
    a=run_liquid_psd_scene(modes{v},fullfile(folder,modes{v}),pixels,0);
    maximum=0;
    for ci=1:26
        G=a.groups{ci};old=prior.F.groups{ci};assert(isequal(G.P3.seg4ids,old.P3.seg4ids));
        for i=1:3
            t=G.tasks{i};valid=a.valid(t.fv,t.li,ci);assert(valid==prior.F.valid(t.fv,t.li,ci));
            if valid
                target=prior.hv(ci,i,G.C.pol_index,v);
                d=abs(a.raw(t.fv,t.li,ci)-target);assert(d<=1e-8);maximum=max(maximum,d);
            end
        end
    end
    channels=[1 9 23 26];b=run_liquid_psd_scene(modes{v},fullfile(folder,[modes{v} '_parallel']),pixels,2,channels);
    assert(isequaln(a.raw(:,:,channels),b.raw(:,:,channels))&&isequal(a.valid(:,:,channels),b.valid(:,:,channels)));
    records{v}=struct('mode',modes{v},'max_delta_K',maximum,'serial_parallel_bitwise',true,'nfail',a.nfail+b.nfail);
    clear a b
end
report=struct('passed',true,'records',{records},'full_scene',false,'max_workers',2);
fid=fopen(fullfile(folder,'summary.json'),'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('LIQUID_SCENE_INTEGRATION_PASS modes=3 channels=26 old_sample_max_K=%.12g parallel_bitwise=1 full_scene=0\n', ...
    max(cellfun(@(r)r.max_delta_K,records)));
end
