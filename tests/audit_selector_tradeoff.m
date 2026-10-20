function report=audit_selector_tradeoff()
% Explore candidate grid sizes; no acceptance threshold or production change.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
C=jsondecode(fileread(fullfile(pdir,'logs','speed_audit_current.json')));C=p3_clone_reference(C);addpath(C.work);
S=load(fullfile(pdir,'data','p3_main_mph_prep_g2_bb5c6ab97c2524e82baac3727f1aae2d.mat'),'P3');P=S.P3;B=P.SEL;
L=load(fullfile(pdir,'data','habit_lut_L4.mat'));
stable=find(B.flag_fallback==0);unstable=find(B.flag_fallback==2);
stable=stable(unique(round(linspace(1,numel(stable),18))));
unstable=unstable(unique(round(linspace(1,numel(unstable),18))));
rows=[stable;unstable];dds=[.5e-6 1e-6 2e-6 4e-6 8e-6];
report=struct('scope','CH23 final prep; deliberately sampled stable and known unstable layers', ...
    'n_stable',numel(stable),'n_unstable',numel(unstable),'n_all_unstable',nnz(B.flag_fallback==2), ...
    'dd_m',dds,'rows',rows,'threshold_decided',false);
T=zeros(numel(rows),numel(dds));TC=T;choice=nan(size(T));metric=T;exact=true;
% Warm all fixed grids before timing.
for j=1:numel(dds),evaluate(rows(1),dds(j),@speed_cached_selector);end
for i=1:numel(rows)
 for j=1:numel(dds)
  t=tic;out=evaluate(rows(i),dds(j),@p3_seg4_select_layer);T(i,j)=toc(t);
  t=tic;fast=evaluate(rows(i),dds(j),@speed_cached_selector);TC(i,j)=toc(t);
  exact=exact&&isequaln(out,fast);
  if ~isempty(out{1}),choice(i,j)=out{1};end
  metric(i,j)=out{5};
 end
end
report.choices=choice;report.match_metric=metric;report.cached_bitwise=exact;
report.baseline_median_seconds=median(T);report.cached_median_seconds=median(TC);
report.choice_changes_stable=sum(choice(1:numel(stable),:)~=choice(1:numel(stable),1),1);
report.choice_changes_unstable=sum(choice(numel(stable)+1:end,:)~=choice(numel(stable)+1:end,1),1);
report.max_abs_metric_change=max(abs(metric-metric(:,1)),[],1);
save(fullfile(C.work,'selector_tradeoff.mat'),'report');
fid=fopen(fullfile(C.work,'selector_tradeoff.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SELECTOR_TRADEOFF dd_um=%s stable_flips=%s unstable_flips=%s exact_cache=%d\n', ...
    mat2str(dds*1e6),mat2str(report.choice_changes_stable),mat2str(report.choice_changes_unstable),exact);

 function out=evaluate(row,dd,selector)
  pixel_index=find(P.fv==B.fov(row)&P.li==B.line(row),1);lv=B.level(row)+1;out=cell(1,10);
  [out{:}]=selector(B.Frime(row),B.rho_rime(row),P.p3inA(pixel_index,lv,1),P.p3inA(pixel_index,lv,2),P.p3inA(pixel_index,lv,3), ...
      L.habit_lut,L.meta,.5,.5,1e-6,dd);
 end
end
