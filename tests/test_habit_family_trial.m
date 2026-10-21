function report=test_habit_family_trial(stage,diagnostic)
% Test only: matched generic inputs; compact selection, global RT habit IDs.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
if nargin&&strcmp(stage,'verify')
    Q=load(diagnostic,'data');report=struct('score_comparisons',verify_scores(Q.data.records));return;
end
B=load(fullfile(pdir,'data','habit_lut_arts34_v1.mat'));
agg=[17 19 23 26 30 32 34];
sets={1:9,sort([1:9 find(ismember(B.meta.arts_ids,agg))]), ...
    sort([1:9 find(~ismember(B.meta.arts_ids,agg)&(1:34)>9)]),1:34};
assert(isequal(cellfun(@numel,sets),[9 16 27 34]));
assert(isequal(sets{2},[1:9 24 25 26 28 30 32 33]));
assert(isequal(union(sets{2},sets{3}),1:34));
catalog=jsondecode(fileread(fullfile(pdir,'data','habit_lut_arts34_v1.mat.json')));
for h=10:34
    rec=catalog.new_habits(h-9);paths=reshape(rec.files,[],2);
    isagg=all(contains(paths(:,1),'Aggregates/'));
    issingle=all(contains(paths(:,1),'SingleCrystals/'));
    assert(xor(isagg,issingle)&&isagg==ismember(rec.arts_id,agg));
end
if nargin&&strcmp(stage,'unit')
    x=[0 1 10 16];y=x;m=x>0;y(m)=sets{2}(x(m));
    assert(isequal(y,[0 1 24 33]));
    assert(isequal(sub2ind([492 100],[1;260;268],repmat(34,3,1)),[16237;16496;16504]));
    assert(distance([1 NaN],[1 NaN])==0);
    report=struct('passed',true);fprintf('FAMILY_UNIT_ASSERT_PASS counts=9,16,27,34 global_mapping=1\n');return;
end
assert(isempty(gcp('nocreate')),'Run in a fresh serial MATLAB process');
started=tic;original=pwd;oldenv=getenv('P3_SOFTMIE_CACHE_DIR');
work=tempname(fullfile(pdir,'scratch'));mkdir(work);
guard=onCleanup(@()finish(original,oldenv,work));cd(work); %#ok<NASGU>
files={fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'), ...
    fullfile(pdir,'data','habit_lut_arts34_v1.mat'),fullfile(pdir,'data','habit_lut_allfreq_v1.mat')};
names={'p3_seg4_select_layer_cached','p3_refine_selection_cached', ...
    'mex_matlab_mrt_P3ICE_TBONLY_DD8_V2_1', ...
    'mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_V1'};
files=[files cellfun(@which,names,'UniformOutput',false)];
hashes=cellfun(@p3_file_md5,files,'UniformOutput',false);
cfg=struct('scene_input_mode','generic','flag_save',0,'flag_imaging',0, ...
    'flag_beam_convolve',0,'reuse_complete_result',false,'capture_rt_fixture',true, ...
    'flag_parallel',0,'num_workers',12,'pin_result',true,'retain_run_diagnostics',true, ...
    'selection_profile','fast8','rt_profile','tb_only_dd8','rt_num_streams',8, ...
    'scene_root',fullfile(fileparts(pdir),'data'),'dataset','snow_sea', ...
    'single_scene','20240113_1844_1150to1250', ...
    'wrf_filename','wrfout_d01_3km_P3_2024-01-13_18:30:00', ...
    'mwri_filename','FY3G_MWRI-_ORBA_L1_20240113_1844_7000M_V1.HDF');
[pixels,sampling]=sample_columns(pdir,cfg);
% Keep the original three-column refinement cohort; each added pixel is a cohort.
batches={[1 34;260 34;268 34]};
for k=4:size(pixels,1),batches{end+1}=pixels(k,:);end %#ok<AGROW>
records=cell(size(batches));compat=zeros(numel(batches),3);
for b=1:numel(batches)
    px=batches{b};cfg.fov_subset=px(:,1)';cfg.line_subset=unique(px(:,2))';
    if b==1,cfg.habit_count=9;A=capture(pdir,cfg);end
    cfg.habit_count=34;D=capture(pdir,cfg);
    assert(strcmp(pwd,work),'P3:FamilyDirectory','Capture failed to restore test directory');
    E=struct('pdir',pdir,'groups',{D.groups},'bank',B, ...
        'memory',containers.Map('KeyType','char','ValueType','any'));
    trials=cell(1,4);
    for k=1:4
        timer=tic;[ids,sel,refine]=choose(E,sets{k});selection_seconds=toc(timer);
        timer=tic;[tb,calls,hits]=replay(E,ids,false);rt_seconds=toc(timer);
        trials{k}=struct('name',sprintf('G%d',numel(sets{k})),'allowed_global_ids',sets{k}, ...
            'ids',{ids},'selection',{sel},'refinement',{refine},'tb_raw_K',tb, ...
            'valid_mask',isfinite(tb), ...
            'selection_seconds',selection_seconds,'rt_seconds',rt_seconds, ...
            'native_calls',calls,'memory_hits',hits);
    end
    for g=1:2
        ch=[9 23];if b==1,assert(isequal(trials{1}.ids{g},A.groups{ch(g)}.P3.seg4ids));end
        assert(isequal(trials{4}.ids{g},D.groups{ch(g)}.P3.seg4ids));
    end
    [oldtb,~,~]=replay(E,trials{1}.ids,true);
    if b>1,A=struct('tb',oldtb);end
    compat(b,:)=[distance(trials{1}.tb_raw_K,A.tb) distance(oldtb,A.tb) distance(trials{4}.tb_raw_K,D.tb)];
    assert(all(compat(b,:)<=1e-8),'P3:FamilyCompatibility','Matched-input compatibility failed');
    low=[1:8 11:18];
    for k=1:4
        assert(distance(trials{k}.tb_raw_K(:,low),A.tb(:,low))<=1e-8);
        trials{k}.delta_vs_G9_K=trials{k}.tb_raw_K-trials{1}.tb_raw_K;
        trials{k}.native_optics=optics(E,trials{k}.ids);
    end
    % All physical input and per-layer state remain in the single diagnostic MAT.
    inputs=cell(1,2);
    for g=1:2,ch=[9 23];G=E.groups{ch(g)};inputs{g}=struct('P3',G.P3,'tasks',{G.tasks});end
    channels=cell(1,26);
    for ch=1:26
        C=E.groups{ch}.C;
        channels{ch}=struct('channel',ch,'sensor_group',C.grp,'frequency_GHz',C.frs, ...
            'pol_index_H1_V2',C.pol_index,'path',C.path,'sideband_averaging','arithmetic mean');
    end
    records{b}=struct('pixels',px,'trials',{trials},'inputs',{inputs},'channels',{channels});
    fprintf('FAMILY_BATCH_ASSERT_PASS batch=%d/%d pixels=%d compatibility_K=%.12g\n',b,numel(batches),size(px,1),max(compat(b,:)));
end
score_comparisons=verify_scores(records);
assert(isequal(hashes,cellfun(@p3_file_md5,files,'UniformOutput',false)));
out=tempname(fullfile(pdir,'tests'));mkdir(out);
data=struct('records',{records},'sampling',sampling,'pixels',pixels,'sets',{sets}, ...
    'arts_ids',B.meta.arts_ids,'habit_names',{B.habits},'source_files',{files},'source_md5',{hashes}, ...
    'config',cfg,'compatibility_K',compat,'optics_note', ...
    'Native per-layer diagnostics at CH9/23/26 use the same 8um production kernel as TB. Native text is rounded; IDs use supplied global IDs.');
save(fullfile(out,'diagnostic.mat'),'data','-v7.3');
scores=cell(1,4);
for k=1:4
    delta=[];changed=0;fallback=0;selected=[];seconds=[0 0];
    for b=1:numel(records)
        t=records{b}.trials{k};delta=[delta;t.delta_vs_G9_K]; %#ok<AGROW>
        seconds=seconds+[t.selection_seconds t.rt_seconds];
        for g=1:2
            id=t.ids{g};base=records{b}.trials{1}.ids{g};
            changed=changed+nnz(id~=base);selected=union(selected,unique(id(:))');
            T=t.selection{g};fallback=fallback+nnz(T.flag_fallback~=0);
        end
    end
    scores{k}=struct('name',sprintf('G%d',numel(sets{k})),'global_ids',sets{k}, ...
        'arts_ids',B.meta.arts_ids(sets{k}),'selected_global_ids',selected, ...
        'changed_layers_vs_G9',changed,'fallback_selection_rows',fallback, ...
        'valid_samples_by_channel',sum(isfinite(delta),1), ...
        'max_abs_delta_by_channel_K',max(abs(delta),[],1,'omitnan'),'mean_delta_by_channel_K',mean(delta,1,'omitnan'), ...
        'selection_seconds',seconds(1),'rt_seconds',seconds(2));
end
report=struct('passed',true,'diagnostic_mat',fullfile(out,'diagnostic.mat'), ...
    'pixels',pixels,'sampling',sampling,'groups',{scores},'compatibility_max_K',max(compat,[],'all'), ...
    'score_monotonic_comparisons',score_comparisons, ...
    'workers',0,'whole_scene',false,'h_evaluated',false,'default_changed',false, ...
    'source_files_unchanged',true,'wall_seconds',toc(started), ...
    'limitations','One scene, at most 12 pixels. Original three also checked against nine-habit main; every pixel checked against original nine-habit native kernel. Refinement percentile is evaluated within each capture cohort, not the full scene. No observational ranking or default switch.');
fid=fopen(fullfile(out,'summary.json'),'w');assert(fid>=0);fwrite(fid,jsonencode(report),'char');fclose(fid);
fprintf('FAMILY_FINAL_ASSERT_PASS compatibility_K=%.12g output=%s\n',max(compat,[],'all'),out);
end

function A=capture(pdir,cfg)
original=pwd;guard=onCleanup(@()cd(original)); %#ok<NASGU>
A=capture_main(pdir,cfg);
end

function A=capture_main(pdir,cfg)
p3_run_override=cfg;run(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
P=captured_rt_fixture{9}.P3;
ix=sub2ind(size(TbMap_raw(:,:,1)),P.fv(:),P.li(:));
tb=reshape(TbMap_raw,[],26);A=struct('groups',{captured_rt_fixture},'tb',tb(ix,:));
end

function [ids,sel,stats]=choose(E,allowed)
HL=E.bank.habit_lut(:,:,allowed);meta=E.bank.meta;meta.nbin=meta.nbin(allowed);
ids=cell(1,2);sel=ids;stats=ids;
for g=1:2
    ch=[9 23];P=E.groups{ch(g)}.P3;parts=cell(1,P.np);
    for ip=1:P.np
        pin=reshape(P.p3inA(ip,:,:),60,5);
        T=p3_seg4_select_col_cached(P.fv(ip),P.li(ip),pin,HL,meta,.5,.5,1e-6,8e-6);
        T.fov=repmat(P.fv(ip),height(T),1);T.line=repmat(P.li(ip),height(T),1);parts{ip}=T;
    end
    T=vertcat(parts{:});[T,stats{g}]=p3_refine_selection_cached(P,T,HL,meta,.5,.5,1e-6,false,2e-6);
    m=isfinite(T.choice_habit);T.choice_habit(m)=reshape(allowed(T.choice_habit(m)),[],1);
    P=p3_finalize_selection(P,T);ids{g}=P.seg4ids;sel{g}=T;
    assert(all(ismember(ids{g}(:),[0 allowed])));
end
end

function [tb,calls,hits]=replay(E,ids,old)
np=numel(E.groups{1}.tasks);tb=nan(np,26);calls=0;hits=0;
for ch=1:26
    G=E.groups{ch};C=G.C;C.memory_seed=E.memory;C.use_tb_cache=true;
    if old&&strcmp(C.path,'MPH')
        bank=load(fullfile(E.pdir,'data','habit_lut_allfreq_v1.mat'));
        name='mex_matlab_mrt_P3ICE_TBONLY_DD8_V2_1';hash=p3_file_md5(which(name));
        for j=1:numel(C.frs)
            f=C.frs(j);if ch==23,f=165.5;end
            [C.frequency_lut{j},C.frequency_gcorr{j}]=p3_lut_at_frequency(bank,f);
            C.frequency_backend{j}=name;C.kernel_hashes{j}=hash;
            C.optical_hashes{j}=p3_hash_value({C.frequency_lut{j},C.frequency_gcorr{j}});
        end
    end
    for ip=1:np
        t=G.tasks{ip};if ~t.ok,continue;end
        pin=[];sid=[];if strcmp(C.path,'MPH'),pin=reshape(G.P3.p3inA(ip,:,:),60,5);sid=ids{C.grp}(:,ip);end
        [v,n,h,entries]=p3_cached_brightness(t,pin,sid,C);calls=calls+n;hits=hits+h;
        for j=1:numel(entries),if ~isempty(entries{j}),a=entries{j};E.memory(a.key)=a.HV;end,end
        tb(ip,ch)=mean(v);
    end
end
end

function O=optics(E,ids)
O=cell(1,3);chs=[9 23 26];
for k=1:3
    ch=chs(k);G=E.groups{ch};C=G.C;
    rows=cell(numel(G.tasks),numel(C.frs));
    for ip=1:numel(G.tasks)
        if ~G.tasks{ip}.ok,continue;end
        pin=reshape(G.P3.p3inA(ip,:,:),60,5);sid=ids{C.grp}(:,ip);
        for j=1:numel(C.frs)
            p3_rt_native(G.tasks{ip},pin,sid,C,j);
            fid=fopen('dotlrt_p3habit_diag.txt','r');assert(fid>=0);
            c=textscan(fid,repmat('%s',1,29),'CommentStyle','#','MultipleDelimsAsOne',true);fclose(fid);
            a=cellfun(@str2double,[c{:}]);assert(size(a,2)==29);
            assert(all(isfinite(a(:,[1:5 7:29])),'all'));
            m=a(:,2)==4;a(m,6)=sid(a(m,1)+1);
            rows{ip,j}=a;
        end
    end
    O{k}=struct('channel',ch,'gas_surface_frequency_GHz',C.frs,'optical_dd_um',8,'rows',{rows});
end
end

function [pixels,S]=sample_columns(pdir,cfg)
opts=cfg;opts.wrf_txt_dir='';opts.salinity_file='';opts.sea_salinity=[];
D=p3_scene_descriptor(pdir,cfg.dataset,cfg.single_scene,opts);assert(~D.legacy);
lat=double(h5read(D.hdf,'/S2/Geolocation/Latitude'));lon=double(h5read(D.hdf,'/S2/Geolocation/Longitude'));
lat=lat(:,D.range(1):D.range(2));lon=lon(:,D.range(1):D.range(2));
A=p3_scene_wrf_pixels(D,lat(:),lon(:));ap=A.ap;n=numel(lat);
atm=DOTLRT_atmosphere_inputs(D.scene,D.slc,ap{2},ap{4},ap{5},ap{6},ap{7}, ...
    ap{9},ap{10},ap{22},ap{8},ap{11},ap{1},ap{14},cfg.dataset,0);
atm=reshape(atm,n,60,9);mass=max(0,atm(:,2:60,7)).*max(0,diff(atm(:,:,1),1,2)); % g/m3 * km = kg/m2
q=mapped(ap{7},n);qr=mapped(ap{10},n);br=mapped(ap{22},n);N=mapped(ap{9},n);
qr(br<1e-15)=0;qr=min(qr,q);qr(qr<1e-14)=0;
fr=zeros(size(q));ok=q>=1e-14&N>=1e-16;fr(ok)=max(0,min(1,qr(ok)./q(ok)));
iwp=sum(mass,2);frime=sum(mass.*fr,2)./iwp;
valid=~A.outside(:)&isfinite(iwp)&iwp>0&isfinite(frime)&all(isfinite(mass),2);
cutsI=quantile(iwp(valid),[1/3 2/3]);cutsF=quantile(frime(valid),[1/3 2/3]);
binI=1+(iwp>cutsI(1))+(iwp>cutsI(2));binF=1+(frime>cutsF(1))+(frime>cutsF(2));
pixels=[1 34;260 34;268 34];cells=zeros(3,3);chosen=zeros(0,4);
for a=1:3
    for b=1:3
        ix=find(valid&binI==a&binF==b);[f,l]=ind2sub(size(lat),ix);px=sortrows([f l],[1 2]);
        px=px(~ismember(px,pixels,'rows'),:);cells(a,b)=size(px,1);
        if isempty(px),continue;end
        pick=px(ceil(size(px,1)/2),:);pixels(end+1,:)=pick;chosen(end+1,:)=[pick a b]; %#ok<AGROW>
    end
end
assert(size(pixels,1)<=12);
ix=sub2ind(size(lat),pixels(:,1),pixels(:,2));
S=struct('scene_identity',D.identity,'source_digests',{D.digests},'thermodynamic_source',A.thermodynamic_source, ...
    'iwp_tercile_cuts_kgm2',cutsI,'frime_tercile_cuts',cutsF,'cell_counts',cells, ...
    'added_pixels_and_bins',chosen,'pixel_IWP_kgm2',iwp(ix),'pixel_mass_weighted_Frime',frime(ix), ...
    'rule','S2 positive IWP valid WRF footprint; ascending (fov,line), lower middle of each nonempty tercile cell, original three excluded. Sampling only; no RT thresholds changed.');
fprintf('FAMILY_SAMPLING_ASSERT_PASS pixels=%d generic=1 no_observation_selection=1\n',size(pixels,1));
end

function y=mapped(x,n)
x=reshape(x,n,59);y=[x(:,1) .5*(x(:,1:58)+x(:,2:59))];
end
function n=verify_scores(records)
n=0;
for b=1:numel(records)
    for g=1:2
        T=records{b}.trials{4}.selection{g};
        for k=1:3
            S=records{b}.trials{k}.selection{g};S=S(isfinite(S.min_M_rho_psd_s4a),:);
            [found,j]=ismember([S.fov S.line S.level],[T.fov T.line T.level],'rows');
            assert(all(found)&&all(T.min_M_rho_psd_s4a(j)<=S.min_M_rho_psd_s4a));
            n=n+height(S);
        end
    end
end
fprintf('FAMILY_SCORE_ASSERT_PASS rows=%d exact_monotonicity=1\n',n);
end
function d=distance(a,b)
assert(isequal(size(a),size(b))&&isequal(isfinite(a),isfinite(b)),'P3:FamilyMask','Validity masks differ');
m=isfinite(a);assert(any(m,'all'));d=max(abs(a(m)-b(m)),[],'all');
end
function finish(original,oldenv,work)
cd(original);setenv('P3_SOFTMIE_CACHE_DIR',oldenv);if isfolder(work),rmdir(work,'s');end
end
