function [SEL,stats]=p3_refine_selection_cached(P3,SEL,HL,meta,THR_COV,THR_MPSD,TIE_REL,use_parallel,dd)
% Frozen trigger/fallback; optional trial grid, default remains 0.5 um.
if nargin<9,dd=2e-6/4;end
validateattributes(dd,{'numeric'},{'scalar','real','finite','positive'});
ef=SEL.flag_fallback==0;
stats=struct('checked',0,'unstable',0,'seconds',0);
if nnz(ef)<=1,return;end
t=tic;
p90r=prctile(abs(SEL.choice_r_s4a(ef)-1),90);
isflag=SEL.flag_fallback~=1 & (abs(SEL.choice_r_s4a-1)>=p90r ...
    | abs(SEL.min_M_rho_psd_s4a-THR_MPSD)<.05 ...
    | (SEL.M2_M_rho_psd_s4a-SEL.min_M_rho_psd_s4a)./max(SEL.min_M_rho_psd_s4a,1e-30)<.05);
rows=find(isflag);
if isempty(rows),stats.seconds=toc(t);return;end
[found,pixel]=ismember([SEL.fov(rows) SEL.line(rows)],[P3.fv(:) P3.li(:)],'rows');
assert(all(found),'P3:SelectionPixel','Unknown refinement pixel');
lv=SEL.level(rows)+1;
params=zeros(numel(rows),5);
for k=1:5
    ix=sub2ind(size(P3.p3inA),pixel,lv,repmat(k,numel(rows),1));
    params(:,k)=P3.p3inA(ix);
end
fr=SEL.Frime(rows);rr=SEL.rho_rime(rows);oldchoice=SEL.choice_habit(rows);
changed=false(numel(rows),1);
if use_parallel
    pool=gcp('nocreate');
    assert(~isempty(pool),'P3:WorkerPoolMissing','Parallel refine requires a running pool; none found (gcp empty). Start it via p3_worker_pool or run through run_p3_scene (the wrapper sets the 1440-min idle timeout; running the main script directly keeps the 30-min default)');
    assert(pool.NumWorkers<=32,'P3:WorkerLimit','Pool has %d workers; at most 32 allowed',pool.NumWorkers);
    parfor k=1:numel(rows)
        ch=p3_seg4_select_layer_cached(fr(k),rr(k),params(k,1),params(k,2),params(k,3), ...
            HL,meta,THR_COV,THR_MPSD,TIE_REL,dd);
        changed(k)=~isempty(ch)&&ch~=oldchoice(k);
    end
else
    for k=1:numel(rows)
        ch=p3_seg4_select_layer_cached(fr(k),rr(k),params(k,1),params(k,2),params(k,3), ...
            HL,meta,THR_COV,THR_MPSD,TIE_REL,dd);
        changed(k)=~isempty(ch)&&ch~=oldchoice(k);
    end
end
r=rows(changed);
SEL.flag_fallback(r)=2;SEL.choice_habit(r)=NaN;
SEL.choice_r_s4a(r)=NaN;SEL.choice_cov_s4a(r)=NaN;
stats.checked=numel(rows);stats.unstable=nnz(changed);stats.seconds=toc(t);
end
