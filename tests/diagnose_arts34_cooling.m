function report=diagnose_arts34_cooling(stage)
% Finite causal experiment; production code, assets and defaults are read-only.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
if nargin>0&&strcmp(stage,'unit')
    s=append_row(struct([]),struct('id',1,'nested',struct));
    s=append_row(s,struct('id',2,'nested',struct('metric',.1)));
    assert(isequal([s.id],[1 2]));
    q=load(fullfile(pdir,'tests','habit34_scene_fixture_v1.mat'),'A');
    assert(isequal(size(reshape(q.A.tb([1 260 268],34,:),3,26)),[3 26]));
    catalog=jsondecode(fileread(fullfile(pdir,'data','habit_lut_arts34_v1.mat.json')));
    for k=1:numel(catalog.new_habits)
        f=reshape(catalog.new_habits(k).files,[],2);
        assert(all(endsWith(f(:,1),'.nc'))&&all(cellfun(@numel,f(:,2))==32));
    end
    report=struct('passed',true);fprintf('COOLING_UNIT_ASSERT_PASS records=2 fixture_shape=3x26 catalogs=25\n');return;
end
assert(isempty(gcp('nocreate')),'P3:DiagnosticPool','Run in an isolated serial MATLAB process');
clock=tic;original=pwd;oldenv=getenv('P3_SOFTMIE_CACHE_DIR');
work=tempname(fullfile(pdir,'scratch'));mkdir(work);
guard=onCleanup(@()finish(original,oldenv,work));cd(work); %#ok<NASGU>
q=load(fullfile(pdir,'tests','habit34_scene_fixture_v1.mat'),'A');Dgold=q.A;
history=jsondecode(fileread(fullfile(pdir,'tests','habit34_scene_v1.json')));
assert(startsWith(history.fixture,[pdir filesep]),'P3:DiagnosticInput','Only local references are allowed');
q=load(history.fixture,'fixture');F=q.fixture;
E=struct('pdir',pdir,'groups',{F.groups},'bank9',load(fullfile(pdir,'data','habit_lut_allfreq_v1.mat')), ...
    'bank34',load(fullfile(pdir,'data','habit_lut_arts34_v1.mat')),'configs',containers.Map, ...
    'memory',containers.Map('KeyType','char','ValueType','any'));
assert(isequaln(E.bank34.habit_lut(1:40,:,1:9),E.bank9.habit_lut));
assert(isequaln(E.bank34.gcorr_lut(1:40,:,1:9),E.bank9.gcorr_lut));
assert(E.bank34.meta.nbin(E.bank34.meta.arts_ids==24)==200);
build=jsondecode(fileread(fullfile(pdir,'logs','arts34_native_build_v1.json')));
E.names9={'mex_matlab_mrt_P3ICE_TBONLY_DD4_V2_1','mex_matlab_mrt_P3ICE_TBONLY_DD8_V2_1'};
E.names34={build.variants(strcmp({build.variants.role},'tb_only_dd4')).name, ...
    build.variants(strcmp({build.variants.role},'tb_only_dd8')).name};
E.reference34=build.variants(strcmp({build.variants.role},'reference')).name;
files=[{fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'),fullfile(pdir,'data','habit_lut_allfreq_v1.mat'), ...
    fullfile(pdir,'data','habit_lut_arts34_v1.mat'),fullfile(pdir,'data','habit_selection_map_L3.mat'), ...
    fullfile(pdir,'data','p3_seg4_freeze_v2.mat')}, ...
    cellfun(@(n)fullfile(pdir,'mex',[n '.' mexext]),[E.names9 E.names34 {E.reference34}],'UniformOutput',false)];
before=cellfun(@p3_file_md5,files,'UniformOutput',false);
ids9=cell(1,2);ids34=ids9;
for g=1:2
    ch=[9 23];assert(isequaln(F.groups{ch(g)}.P3.p3inA,Dgold.groups{ch(g)}.P3.p3inA));
    ids9{g}=F.groups{ch(g)}.P3.seg4ids;ids34{g}=Dgold.groups{ch(g)}.P3.seg4ids;
end
data=struct('input_fixture',history.fixture,'columns',[1 34;260 34;268 34], ...
    'habit_names',{E.bank34.habits},'arts_ids',E.bank34.meta.arts_ids,'source_files',{files}, ...
    'source_md5_before',{before},'ids9',{ids9},'ids34',{ids34});

% A/B/C isolate code and LUT dimensions while retaining exactly the same IDs.
[A,sa]=replay(E,9,false,8,ids9);
assert(same(A,reshape(F.tb([1 260 268],34,:),3,26))<=1e-8,'P3:DiagnosticA','Nine-habit replay changed');
[B,sb]=replay(E,9,true,8,ids9);[C,sc]=replay(E,34,true,8,ids9);
[D,sd]=replay(E,34,true,8,ids34);
compat=[same(A,B) same(B,C) same(D,reshape(Dgold.tb([1 260 268],34,:),3,26))];
assert(all(compat<=1e-8),'P3:DiagnosticCompatibility','Kernel/LUT/golden mismatch; stop attribution');
low=[1:8 11:18];assert(same(A(:,low),D(:,low))<=1e-8);
data.controls=struct('A',A,'B',B,'C',C,'D',D,'stats',[sa sb sc sd]);
fprintf('COOLING_CONTROL_ASSERT_PASS compatibility_K=%.12g expansion_K=%.12g low_HG_K=0\n',max(compat),same(D,A));

% Actual changed layers only. Each counterfactual alters one physical column.
layers=struct([]);n=0;
for g=1:2
    chs=group_channels(E,g);[lv,ip]=find(ids9{g}~=ids34{g});
    for k=1:numel(lv)
        n=n+1;alter=ids34;alter{g}(lv(k),ip(k))=ids9{g}(lv(k),ip(k));
        mask=false(3,26);mask(ip(k),chs)=true;
        R=replay(E,34,true,8,alter,D,mask);delta=R(ip(k),:)-D(ip(k),:);
        ch=chs(1);t=E.groups{ch}.tasks{ip(k)};
        oldsel=selection_row(F.groups{ch}.P3.SEL,t.fv,lv(k)-1);
        newsel=selection_row(Dgold.groups{ch}.P3.SEL,t.fv,lv(k)-1);
        row=struct('group',g,'pixel',ip(k),'fov',t.fv,'line',t.li,'input_row',lv(k), ...
            'level',lv(k)-1,'height_km',t.atm(lv(k),1),'pressure_hPa',t.atm(lv(k),2), ...
            'temperature_K',t.atm(lv(k),3),'old_id',ids9{g}(lv(k),ip(k)), ...
            'new_id',ids34{g}(lv(k),ip(k)),'old_selection',oldsel,'new_selection',newsel, ...
            'warming_if_restored_K',delta,'max_abs_K',finite_max(abs(delta)));
        layers=append_row(layers,row);
        fprintf('COOLING_LAYER_PROGRESS layer=%d/%d group=%d fov=%d level=%d max_K=%.8g\n',k,numel(lv),g,t.fv,lv(k)-1,layers(n).max_abs_K);
    end
end
data.layers=layers;
newids=unique([layers.new_id]);newids=newids(newids>9);habit=struct([]);
for k=1:numel(newids)
    h=newids(k);alter=ids34;
    for g=1:2,m=ids34{g}==h;alter{g}(m)=ids9{g}(m);end
    R=replay(E,34,true,8,alter,D,affected(E,ids34,alter));
    row=struct('internal_id',h,'arts_id',E.bank34.meta.arts_ids(h), ...
        'name',E.bank34.habits{h},'warming_if_restored_K',R-D,'max_abs_K',same(R,D));
    habit=append_row(habit,row);
end
alter=ids34;fallback_changed=0;
for g=1:2,m=ids9{g}==0&ids34{g}>0;fallback_changed=fallback_changed+nnz(m);alter{g}(m)=0;end
fallback_tb=replay(E,34,true,8,alter,D,affected(E,ids34,alter));
[~,order]=sort([layers.max_abs_K],'descend');alter=ids34;cumulative=nan(3,26,numel(order));
running=D;
for k=1:numel(order)
    L=layers(order(k));alter{L.group}(L.input_row,L.pixel)=L.old_id;
    mask=false(3,26);mask(L.pixel,group_channels(E,L.group))=true;
    running=replay(E,34,true,8,alter,running,mask);cumulative(:,:,k)=running;
end
assert(same(running,C)<=1e-8,'P3:DiagnosticRecovery','Restoring all layers did not recover C');
data.habits=habit;data.fallback=struct('changed_layers',fallback_changed,'tb',fallback_tb,'warming_K',fallback_tb-D);
data.cumulative=struct('layer_order',order,'tb',cumulative,'all_restored_max_K',same(running,C));
fprintf('COOLING_ATTRIBUTION_ASSERT_PASS changed_layers=%d restored_K=%.12g fallback_layers=%d\n',numel(layers),same(running,C),fallback_changed);

% 2 catalogs x 2 selection grids x 2 optics grids, with frozen refine rules.
precision=struct([]);j=0;grids={'fast8','validated'};selection_checks=struct([]);
for nh=[9 34]
    if nh==9,bank=E.bank9;else,bank=E.bank34;end
    for k=1:2
        [ids,sel,stats]=select_all(E,bank,grids{k});
        if nh==9,baseline=ids9;else,baseline=ids34;end
        flips=sum(cellfun(@(x,y)nnz(x~=y),ids,baseline));
        if k==1,assert(flips==0,'P3:DiagnosticSelection','Rebuilt fast8 differs from saved final choices');end
        row=struct('habits',nh,'profile',grids{k},'ids',{ids},'SEL',{sel},'stats',{stats},'flips_vs_fast8',flips);
        selection_checks=append_row(selection_checks,row);
        for dd=[4 8]
            j=j+1;[tb,s]=replay(E,nh,nh==34,dd,ids);
            row=struct('habits',nh,'selection',grids{k},'optical_dd_um',dd, ...
                'tb',tb,'flips_vs_fast8',flips,'stats',s,'delta_vs_catalog_fast8_dd8_K',tb-ternary_tb(nh,A,D));
            precision=append_row(precision,row);
            fprintf('COOLING_PRECISION_PROGRESS habits=%d selection=%s optics_um=%d max_K=%.8g\n',nh,grids{k},dd,same(tb,ternary_tb(nh,A,D)));
        end
    end
end
fixed4=replay(E,34,true,4,ids34);
data.precision=precision;data.selection_checks=selection_checks;
data.fixed_ids_dd4=struct('tb',fixed4,'delta_vs_dd8_K',fixed4-D,'max_abs_K',same(fixed4,D));

% Native diagnostics use the already compiled full reference (4 um). No MEX edit.
optics=struct([]);n=0;
for g=1:2
    chs=group_channels(E,g);
    for ch=chs
        cfg=config(E,ch,34,true,4);cfg.frequency_backend(:)={E.reference34};
        for ip=1:3
            t=E.groups{ch}.tasks{ip};if ~t.ok,continue;end
            pin=reshape(E.groups{ch}.P3.p3inA(ip,:,:),60,5);
            for f=1:numel(cfg.frs)
                n=n+1;p3_rt_native(t,pin,ids9{g}(:,ip),cfg,f);old=read_native_diag();
                p3_rt_native(t,pin,ids34{g}(:,ip),cfg,f);fresh=read_native_diag();
                assert(isequaln(old(:,1:3),fresh(:,1:3)));
                row=struct('group',g,'channel',ch,'pixel',ip,'frequency_GHz',cfg.frs(f), ...
                    'old',old,'new',fresh);
                optics=append_row(optics,row);
            end
        end
    end
end
data.native_optics_columns={'level','seg','member','Dlo_m','Dhi_m','native_habit_id_I1', ...
    'Nint','IP3cov','Ihabcov','IP3seg_kg_m3','r','Kab0_m_inv','Ksca0_m_inv','g0', ...
    'Kab_m_inv','Ksca_m_inv','g','fb_mfrac','Tclamp','rflag','selflag','freq_GHz','T_K','mu','lambda','n0','Frime','rho_rime','mph_fb'};
data.native_optics=optics;
data.native_optics_note='Existing Fortran ASCII has five significant digits; IDs >9 print as *. Use forced input IDs, never infer IDs from the missing ASCII field. Optics are 4 um reference diagnostics, not 8 um production optics.';
fprintf('COOLING_OPTICS_ASSERT_PASS paired_profiles=%d columns=29 optics_um=4\n',numel(optics));

data.lut_audit=audit_official(E,newids);
after=cellfun(@p3_file_md5,files,'UniformOutput',false);
assert(isequal(before,after),'P3:DiagnosticMutation','A protected input changed');
data.source_md5_after=after;
[~,tag]=fileparts(tempname);out=fullfile(pdir,'tests',['arts34_cooling_' tag]);mkdir(out);
report=summarize(data,compat,toc(clock),out);data.report=report;
save(fullfile(out,'diagnostic.mat'),'data','-v7.3');
fid=fopen(fullfile(out,'summary.json'),'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
products=dir(out);assert(nnz(~[products.isdir])==2,'P3:DiagnosticProducts','Exactly MAT and JSON expected');
fprintf('COOLING_FINAL_ASSERT_PASS compatibility_K=%.12g layers=%d precision_cases=8 frozen_unchanged=1 workers=0 report=%s\n',max(compat),numel(layers),fullfile(out,'summary.json'));
end

function C=config(E,ch,nh,h34,dd)
key=sprintf('%d_%d_%d_%d',ch,nh,h34,dd);
if isKey(E.configs,key),C=E.configs(key);return;end
C=E.groups{ch}.C;C.memory_seed=E.memory;C.use_tb_cache=true;
if strcmp(C.path,'MPH')
    if nh==9,bank=E.bank9;else,bank=E.bank34;end
    if h34,names=E.names34;else,names=E.names9;end
    name=names{1+(dd==8)};hash=p3_file_md5(fullfile(E.pdir,'mex',[name '.' mexext]));
    for j=1:numel(C.frs)
        f=C.frs(j);if ch==23,f=165.5;end % Preserve the approved CH23 optical convention.
        [C.frequency_lut{j},C.frequency_gcorr{j}]=p3_lut_at_frequency(bank,f);
        C.frequency_backend{j}=name;C.kernel_hashes{j}=hash;
        C.optical_hashes{j}=p3_hash_value({C.frequency_lut{j},C.frequency_gcorr{j}});
    end
    C.cache_identity=p3_hash_value({C.cache_identity,nh,h34,dd});
end
assert(C.ns==8&&C.nz==60&&strcmp(C.physics_mode,'MPH'));
E.configs(key)=C;
end

function [tb,stats]=replay(E,nh,h34,dd,ids,tb,mask)
if nargin<6,tb=nan(3,26);end
if nargin<7,mask=true(3,26);end
clock=tic;calls=0;hits=0;
for ch=1:26
    if ~any(mask(:,ch)),continue;end
    C=config(E,ch,nh,h34,dd);G=E.groups{ch};
    for ip=find(mask(:,ch))'
        t=G.tasks{ip};if ~t.ok,continue;end
        if strcmp(C.path,'HG'),pin=[];sid=[];
        else,pin=reshape(G.P3.p3inA(ip,:,:),60,5);sid=ids{C.grp}(:,ip);end
        [v,n,h,entries]=p3_cached_brightness(t,pin,sid,C);
        for j=1:numel(entries),if ~isempty(entries{j}),a=entries{j};E.memory(a.key)=a.HV;end,end
        tb(ip,ch)=mean(v);calls=calls+n;hits=hits+h;
    end
end
stats=struct('native_calls',calls,'memory_hits',hits,'wall_seconds',toc(clock));
end

function chs=group_channels(E,g)
chs=find(cellfun(@(x)strcmp(x.C.path,'MPH')&&x.C.grp==g,E.groups));
end

function mask=affected(E,old,new)
mask=false(3,26);
for g=1:2,ip=find(any(old{g}~=new{g},1));mask(ip,group_channels(E,g))=true;end
end

function s=selection_row(T,fv,lv)
k=find(T.fov==fv&T.level==lv);assert(numel(k)<=1);
if isempty(k),s=struct;else,s=table2struct(T(k,:));end
end

function [ids,sel,stats]=select_all(E,bank,profile)
policy=p3_selection_policy(profile);ids=cell(1,2);sel=ids;stats=ids;
for g=1:2
    chs=group_channels(E,g);P=E.groups{chs(1)}.P3;parts=cell(1,3);
    for ip=1:3
        pin=reshape(P.p3inA(ip,:,:),60,5);
        T=p3_seg4_select_col_cached(P.fv(ip),P.li(ip),pin,bank.habit_lut,bank.meta,.5,.5,1e-6,policy.selection_dd_um*1e-6);
        T.fov=repmat(P.fv(ip),height(T),1);T.line=repmat(P.li(ip),height(T),1);parts{ip}=T;
    end
    T=vertcat(parts{:});[T,stats{g}]=p3_refine_selection_cached(P,T,bank.habit_lut,bank.meta,.5,.5,1e-6,false,policy.refinement_dd_um*1e-6);
    P=p3_finalize_selection(P,T);ids{g}=P.seg4ids;sel{g}=T;
end
end

function A=read_native_diag()
fid=fopen('dotlrt_p3habit_diag.txt','r');assert(fid>=0,'P3:DiagnosticMissing','Native diagnostic not emitted');
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
c=textscan(fid,repmat('%s',1,29),'CommentStyle','#','Delimiter',{' ','\t','\n'},'MultipleDelimsAsOne',true);
A=cellfun(@str2double,[c{:}]);assert(size(A,2)==29&&~isempty(A));
assert(all(isfinite(A(:,[1:5 7:29])),'all'),'P3:DiagnosticParse','Unexpected missing fields');
end

function audit=audit_official(E,ids)
root=fullfile(E.pdir,'data','arts34_sources_v1');raw=fullfile(root,'raw','SSD');
addpath(fullfile(root,'interface','DataInterfaces','Matlab'));
catalog=jsondecode(fileread(fullfile(E.pdir,'data','habit_lut_arts34_v1.mat.json')));
B=E.bank34;records=struct([]);
for h=ids
    rec=catalog.new_habits(h-9);assert(rec.internal_id==h&&rec.arts_id==B.meta.arts_ids(h));
    files=reshape(rec.files,[],2);nb=size(files,1);L=zeros(nb,size(B.habit_lut,2));
    massratio=zeros(nb,1);angle_closure=[];shapemass=zeros(nb,1);metadata_checked=false;
    for b=1:nb
        file=fullfile(raw,files{b,1});assert(strcmp(p3_file_md5(file),files{b,2}),'P3:DiagnosticSSDHash','Official SSD file changed');
        if ~metadata_checked
            info=fileread(fullfile(fileparts(fileparts(file)),'DataSummary.txt'));
            assert(contains(info,sprintf('HABIT_IDENT=%d',rec.arts_id))&&contains(info,'ORIENT_TYPE=totally_random'));
            metadata_checked=true;
        end
        [~,af]=ssdb_read_ncfile(file,[],[],true);lo=max(af(af<=min(B.freqs5)));hi=min(af(af>=max(B.freqs5)));
        [ssd,fv,tv,nodata]=ssdb_read_ncfile(file,[lo hi]);shape=ssd(1,1).ShapeData;
        L(b,1:2)=[shape.diameter_max shape.diameter_vol_eq];
        shapemass(b)=shape.mass;massratio(b)=(917*pi/6*shape.diameter_vol_eq^3)/shape.mass;
        for it=1:3
            t=find(tv==B.Tgrid(it));assert(isscalar(t)&&~any(nodata(:,t)));
            za=[];for f=1:numel(fv),za=union(za,ssd(f,t).SingleScatteringData.za_scat(:));end
            z=zeros(numel(fv),numel(za));ext=zeros(numel(fv),1);ab=ext;
            for f=1:numel(fv)
                S=ssd(f,t).SingleScatteringData;z(f,:)=interp1(S.za_scat(:),S.phaMat_data(:,1,1,1,1),za,'linear');
                ext(f)=S.extMat_data;ab(f)=S.absVec_data;
            end
            theta=za*pi/180;
            angle_closure=[angle_closure;2*pi*trapz(theta,z.*sin(theta)',2)./max(ext-ab,realmin)]; %#ok<AGROW>
            ev=interp1(fv,ext,B.freqs5,'linear');av=interp1(fv,ab,B.freqs5,'linear');zz=interp1(fv,z,B.freqs5,'linear');
            gg=trapz(theta,zz.*(cos(theta).*sin(theta))',2)./trapz(theta,zz.*sin(theta)',2);
            av=max(0,min(av,ev));ev=max(0,ev);
            for f=1:numel(B.freqs5),L(b,2+(f-1)*9+(it-1)*3+(1:3))=[ev(f) av(f) gg(f)];end
        end
    end
    [d,ix]=sort(L(:,1));L=L(ix,:);[d,~,k]=unique(d);merged=zeros(numel(d),size(L,2));
    for b=1:numel(d),merged(b,:)=mean(L(k==b,:),1);end
    actual=B.habit_lut(1:B.meta.nbin(h),:,h);
    assert(isequaln(merged,actual),'P3:DiagnosticLUT','Official reconstruction differs; preserve the existing asset');
    nb=B.meta.nbin(h);assert(all(all(B.habit_lut(nb+1:end,:,h)==0)));
    row=struct('internal_id',h,'arts_id',B.meta.arts_ids(h),'name',B.habits{h}, ...
        'source_files_verified',size(files,1),'effective_bins',nb,'exact_reconstruction',true, ...
        'dmax_m',[min(actual(:,1)) max(actual(:,1))],'mass_kg',[min(shapemass) max(shapemass)], ...
        'mass_from_Dveq_over_official_mass',[min(massratio) max(massratio)], ...
        'phase_integral_over_Csca',[min(angle_closure) max(angle_closure)], ...
        'temperatures_K',B.Tgrid,'frequencies_Hz',B.freqs5);
    records=append_row(records,row);
    fprintf('COOLING_LUT_ASSERT_PASS internal_id=%d arts_id=%d bins=%d exact_reconstruction=1\n',h,B.meta.arts_ids(h),nb);
end
audit=struct('source_version',catalog.source_version,'records',records,'legacy9_exact',true, ...
    'sphere_bins',B.meta.nbin(B.meta.arts_ids==24),'no_extrapolation',true,'gcorr_enabled',false);
end

function r=summarize(data,compat,seconds,out)
P=data.precision;N=struct([]);
for k=1:numel(P)
    row=rmfield(P(k),{'tb','delta_vs_catalog_fast8_dd8_K'});
    row.delta=signed_summary(P(k).delta_vs_catalog_fast8_dd8_K);N=append_row(N,row);
end
H=data.habits;for k=1:numel(H),H(k).warming_summary=signed_summary(H(k).warming_if_restored_K);end
if ~isempty(H),H=rmfield(H,'warming_if_restored_K');end
L=data.layers;[~,ix]=sort([L.max_abs_K],'descend');top=L(ix(1:min(10,numel(ix))));
for k=1:numel(top)
    v=top(k).warming_if_restored_K;v(~isfinite(v))=0;[~,ch]=max(abs(v));
    j=find([data.native_optics.channel]==ch&[data.native_optics.pixel]==top(k).pixel,1);
    O=data.native_optics(j);m=O.old(:,1)==top(k).level&O.old(:,2)==4;
    a=O.old(m,:);b=O.new(m,:);assert(size(a,1)==1&&size(b,1)==1);
    top(k).reference_optics=struct('channel',ch,'frequency_GHz',O.frequency_GHz,'optical_dd_um',4, ...
        'old',optical_row(a),'new',optical_row(b));
end
r=struct('passed',true,'columns',data.columns,'channels',1:26,'streams',8,'beam_convolve',false, ...
    'workers',0,'whole_scene',false,'observational_accuracy_validated',false,'compatibility_max_K',compat, ...
    'expansion',signed_summary(data.controls.D-data.controls.A),'changed_layers',numel(L),'habit_restore',H, ...
    'top_layers',top,'fallback_restore',struct('layers',data.fallback.changed_layers,'warming',signed_summary(data.fallback.warming_K)), ...
    'cumulative_recovery_max_K',data.cumulative.all_restored_max_K,'precision',N, ...
    'fixed_ids_optics_dd4_vs_dd8',signed_summary(data.fixed_ids_dd4.delta_vs_dd8_K), ...
    'lut_audit',data.lut_audit,'native_diagnostic_note',data.native_optics_note, ...
    'production_and_assets_unchanged',true,'wall_seconds',seconds,'diagnostic_mat',fullfile(out,'diagnostic.mat'));
end

function s=optical_row(a)
s=struct('P3_seg4_mass_kg_m3',a(10),'r',a(11),'Kab_pre_m_inv',a(12),'Ksca_pre_m_inv',a(13), ...
    'Kab_post_m_inv',a(15),'Ksca_post_m_inv',a(16),'g',a(17),'outside_lut_mass_fraction',a(18), ...
    'mass_specific_scattering_m2_kg',a(16)/max(a(10),realmin));
end

function r=signed_summary(x)
r=repmat(struct('channel',0,'valid_count',0,'min_K',0,'max_K',0,'mean_K',0,'max_abs_K',0),1,size(x,2));
for ch=1:size(x,2)
    v=x(:,ch);v=v(isfinite(v));r(ch).channel=ch;r(ch).valid_count=numel(v);
    if ~isempty(v),r(ch).min_K=min(v);r(ch).max_K=max(v);r(ch).mean_K=mean(v);r(ch).max_abs_K=max(abs(v));end
end
end

function x=ternary_tb(nh,A,D)
if nh==9,x=A;else,x=D;end
end

function v=same(a,b)
assert(isequal(isfinite(a),isfinite(b)),'P3:DiagnosticMask','Valid masks differ');
v=finite_max(abs(a-b));
end

function v=finite_max(x)
x=x(isfinite(x));if isempty(x),v=0;else,v=max(x(:));end
end

function a=append_row(a,row)
if isempty(a),a=row;else,a(end+1)=row;end
end

function finish(original,oldenv,work)
cd(original);setenv('P3_SOFTMIE_CACHE_DIR',oldenv);
if isfolder(work),rmdir(work,'s');end % Only this invocation's native text files.
end
