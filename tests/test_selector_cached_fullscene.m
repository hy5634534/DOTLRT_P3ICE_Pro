function report=test_selector_cached_fullscene(workers)
% All saved CH23 candidate layers + original dd/4 decision set, no RT approximation.
if nargin<1,workers=8;end
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(pdir,fullfile(pdir,'functions'));
p3_resource_policy(struct('num_workers',workers));
assert(workers>=1&&workers<=32&&workers==fix(workers));
pool=gcp('nocreate');if ~isempty(pool),delete(pool);end
pool=parpool('local',workers);guard=onCleanup(@()delete(pool));
pc=fullfile(pdir,'data','p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat');
Q=load(pc,'P3');P=Q.P3;B=P.SEL;L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
HL=L.habit_lut;meta=L.meta;n=height(B);
[found,pixel]=ismember([B.fov B.line],[P.fv(:) P.li(:)],'rows');assert(all(found));
params=zeros(n,5);
for k=1:5,params(:,k)=P.p3inA(sub2ind(size(P.p3inA),pixel,B.level+1,repmat(k,n,1)));end
fr=B.Frime;rr=B.rho_rime;
original={'choice_habit','choice_r_s4a','choice_cov_s4a','flag_fallback', ...
    'min_M_rho_psd_s4a','M2_M_rho_psd_s4a','Mall_s4a_kgm3','dhi_m'};
expected=B{:,original};unst=find(B.flag_fallback==2);
% Frozen post-refinement rows have erased their three coarse choice fields.
for k=unst'
    out=cell(1,10);[out{:}]=p3_seg4_select_layer(fr(k),rr(k),params(k,1),params(k,2),params(k,3),HL,meta,.5,.5,1e-6,2e-6);
    expected(k,:)=[out{[1 2 3 4 5 6 10 8]}];
end
got=zeros(size(expected));t=tic;chunks=0;
for first=1:10000:n
    ix=first:min(first+9999,n);a=params(ix,:);f=fr(ix);r=rr(ix);block=zeros(numel(ix),8);
    parfor k=1:numel(ix)
        out=cell(1,10);[out{:}]=p3_seg4_select_layer_cached(f(k),r(k),a(k,1),a(k,2),a(k,3),HL,meta,.5,.5,1e-6,2e-6);
        block(k,:)=[out{[1 2 3 4 5 6 10 8]}];
    end
    assert(isequaln(block,expected(ix,:)),'P3:CoarseChanged','Cached coarse outputs differ');
    got(ix,:)=block;chunks=chunks+1;
    fprintf('SELECTOR_COARSE_PASS %d/%d elapsed=%.3fs\n',ix(end),n,toc(t));
end
coarse_seconds=toc(t);coarse=B;coarse{:,original}=got;
[refined,stats]=p3_refine_selection_cached(P,coarse,HL,meta,.5,.5,1e-6,true);
assert(isequaln(refined,B),'P3:RefinementChanged','Final table differs from frozen full scene');
F=p3_finalize_selection(P,refined);assert(isequaln(F.seg4ids,P.seg4ids));
% Compare every output at several grids, including cache invalidation by table and nbin.
rows=unique([round(linspace(1,n,128))';unst]);dds=[.5e-6 1e-6 2e-6 4e-6 8e-6];
for j=1:numel(dds)
    a=params(rows,:);f=fr(rows);r=rr(rows);dd=dds(j);exact=false(numel(rows),1);
    parfor k=1:numel(rows)
        x=cell(1,10);y=x;
        [x{:}]=p3_seg4_select_layer(f(k),r(k),a(k,1),a(k,2),a(k,3),HL,meta,.5,.5,1e-6,dd);
        [y{:}]=p3_seg4_select_layer_cached(f(k),r(k),a(k,1),a(k,2),a(k,3),HL,meta,.5,.5,1e-6,dd);
        exact(k)=isequaln(x,y);
    end
    assert(all(exact));fprintf('SELECTOR_ALL_OUTPUTS_PASS dd_um=%g n=%d\n',dd*1e6,numel(rows));
end
% Column helper must preserve row creation, including Fr=0 and Fr=1 early returns.
cols=unique([pixel(rows(1:min(20,end)));find(~any(P.p3inA(:,:,3)>0,2),1)]);
for k=cols'
    pin=squeeze(P.p3inA(k,:,:));
    x=p3_seg4_select_col(P.fv(k),P.li(k),pin,HL,meta,.5,.5,1e-6);
    y=p3_seg4_select_col_cached(P.fv(k),P.li(k),pin,HL,meta,.5,.5,1e-6);
    assert(isequaln(x,y));
end
k=rows(1);H=HL;H(:,2,1)=H(:,2,1)*1.01;mm=meta;mm.nbin(1)=mm.nbin(1)-1;
for z=1:2
    if z==1,h=H;m=meta;else,h=HL;m=mm;end
    x=cell(1,10);y=x;
    [x{:}]=p3_seg4_select_layer(fr(k),rr(k),params(k,1),params(k,2),params(k,3),h,m,.5,.5,1e-6,.5e-6);
    [y{:}]=p3_seg4_select_layer_cached(fr(k),rr(k),params(k,1),params(k,2),params(k,3),h,m,.5,.5,1e-6,.5e-6);
    assert(isequaln(x,y));
end
report=struct('passed',true,'workers',workers,'n_coarse',n,'coarse_seconds',coarse_seconds, ...
    'refinement',stats,'final_table_bitwise',true,'final_ids_bitwise',true,'all_outputs_cases',numel(rows)*numel(dds), ...
    'source_prep_md5',p3_file_md5(pc),'delta_TB_from_identical_RT_inputs_K',0);
[~,tag]=fileparts(tempname);file=fullfile(pdir,'results',['selector_cached_fullscene_' tag '.mat']);save(file,'report');
fid=fopen([file '.json'],'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SELECTOR_FULLSCENE_COMPLETE %s\n%s\n',file,jsonencode(report));
end
