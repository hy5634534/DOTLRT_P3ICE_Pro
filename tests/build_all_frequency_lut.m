function L = build_all_frequency_lut()
% Full frequency bank; original builder retained in the read-only source project.
% p3_build_habit_lut_L4  Level 4: 9-habit 候选集 LUT (habits 1-4 与 L3 完全同码同值)
%   1=EvansSnowAggregate_Id1 2=IconGraupel_Id29 3=GemGraupel_Id33 4=8ColumnAggregate_Id8
%   5=IconSnow_Id28 6=LargeBlockAggregate_Id22 7=LargeColumnAggregate_Id18
%   8=LargePlateAggregate_Id20 9=SmallBlockAggregate_Id21
%   输出 data/habit_lut_L4.mat (habit_lut 40x47x9, gcorr_lut 40x15x9, meta)
%   实验时按 4 槽切片传给 L3 mex (Fortran 接口不变)
proj = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(proj,'functions'));
assert(~isfile(fullfile(proj,'data','habit_lut_allfreq_v1.mat')),'P3:ExistingLUT','Preserve built frequency bank');
datadir = fullfile(proj,'data');
if ~exist(datadir,'dir'), mkdir(datadir); end
routes=p3_all_channel_routes([9 10 19:26]);
freqs5=unique(round([89 165.5 176.31 179.91 181.31 routes.freqs],7))*1e9;nf=numel(freqs5);
Tgrid  = [190, 230, 270];
habits = {'EvansSnowAggregate_Id1','IconGraupel_Id29','GemGraupel_Id33','8ColumnAggregate_Id8', ...
          'IconSnow_Id28','LargeBlockAggregate_Id22','LargeColumnAggregate_Id18', ...
          'LargePlateAggregate_Id20','SmallBlockAggregate_Id21'};
srcbase = '/home/heym/project/FY3G/DOTLRT_SSD_beta/matlab/data/input/';
maxbin = 40;
rho_ice = 917;
theta_cut = 2; nfit = 3;
habit_lut = zeros(maxbin, 2+9*nf, 9);
gcorr_lut = zeros(maxbin, 3*nf, 9);
meta = struct('freqs5',freqs5,'Tgrid',Tgrid,'habits',{habits},'srcbase',srcbase, ...
    'nbin',zeros(1,9),'dmax_range',zeros(9,2),'nclamp_abs',zeros(1,9),'nclamp_ext',zeros(1,9), ...
    'g_forward', struct('theta_cut',theta_cut,'nfit',nfit,'method','gauss-fit-lin-log'));
angs = (0:180)'*pi/180; cmu = cos(angs); swt = sin(angs);
for h = 1:9
  p = fullfile(srcbase, habits{h});
  if ~exist(p,'dir'), error('missing %s', habits{h}); end
  F  = load(fullfile(p,'frequency_data_ice.mat'),'frequency_data_ice');
  T  = load(fullfile(p,'temperature_data_ice.mat'),'temperature_data_ice');
  A  = load(fullfile(p,'abs_data_ice.mat'),'abs_data_ice');
  E  = load(fullfile(p,'ext_data_ice.mat'),'ext_data_ice');
  P  = load(fullfile(p,'pha_data_ice.mat'),'pha_data_ice');
  Dm = load(fullfile(p,'Dmax_data_ice.mat'),'Dmax_data_ice');
  Dv = load(fullfile(p,'Dveq_data_ice.mat'),'Dveq_data_ice');
  fmat = F.frequency_data_ice; tmat = T.temperature_data_ice;
  amat = A.abs_data_ice;      emat = E.ext_data_ice;
  pmat = P.pha_data_ice;      dmax = Dm.Dmax_data_ice; dveq = Dv.Dveq_data_ice;
  nb = find(dmax>0, 1, 'last');
  dmax = dmax(1:nb); dveq = dveq(1:nb);
  [du,~,ic] = unique(dmax, 'stable');
  if numel(du) < nb
    fprintf('  %s: 同 Dmax 质量变体合并 %d -> %d 档\n', habits{h}, nb, numel(du));
    dmax = du; dveq2 = zeros(size(du));
    for gi = 1:numel(du)
      g = find(ic==gi);
      dveq2(gi) = mean(dveq(g));
      amat(gi,:)   = mean(amat(g,:),1);
      emat(gi,:)   = mean(emat(g,:),1);
      pmat(gi,:,:,:) = mean(pmat(g,:,:,:),1);
      fmat(gi,:)   = mean(fmat(g,:),1);
      tmat(gi,:)   = mean(tmat(g,:),1);
    end
    nb = numel(du); dveq = dveq2;
    amat(nb+1:end,:) = 0; emat(nb+1:end,:) = 0;
    pmat(nb+1:end,:,:,:) = 0; fmat(nb+1:end,:) = 0; tmat(nb+1:end,:) = 0;
  end
  if any(diff(dmax)<=0), error('%s: Dmax 非单调递增', habits{h}); end
  meta.nbin(h) = nb; meta.dmax_range(h,:) = [dmax(1) dmax(end)];
  fprintf('== %s: %d 档, Dmax [%.4g, %.4g] mm\n', habits{h}, nb, dmax(1)*1e3, dmax(end)*1e3);
  for ib = 1:nb
    ngrp = sum(fmat(ib,:)>0); assert(mod(ngrp,3)==0);
    fvals = fmat(ib,1:ngrp); tvals = tmat(ib,1:ngrp);
    evals = emat(ib,1:ngrp); avals = amat(ib,1:ngrp);
    habit_lut(ib,1,h) = dmax(ib); habit_lut(ib,2,h) = dveq(ib);
    for t = 1:3
      it = t:3:ngrp;
      assert(all(tvals(it)==Tgrid(t)));
      fv = fvals(it); ev = evals(it); av = avals(it);
      for f = 1:nf
        assert(freqs5(f)>=min(fv) && freqs5(f)<=max(fv), ...
          '%s bin%d: 通道 %.3g GHz 超出频率覆盖', habits{h}, ib, freqs5(f)/1e9);
      end
      e5 = interp1(fv, ev, freqs5, 'linear');
      a5 = interp1(fv, av, freqs5, 'linear');
      z11mat = reshape(pmat(ib,it,:,1), numel(fv), 181);
      z5 = interp1(fv, z11mat, freqs5, 'linear');
      g5 = trapz(angs, (z5.*cmu').*swt', 2) ./ trapz(angs, z5.*swt', 2);
      g5 = g5(:);
      g5c = zeros(nf,1);
      for f = 1:nf
        g5c(f) = g_forward_correct(z5(f,:)', theta_cut, nfit);
      end
      k_abs = a5<0 | a5>e5; meta.nclamp_abs(h) = meta.nclamp_abs(h) + nnz(k_abs);
      a5 = max(0, min(a5, e5));
      k_ext = e5<0; meta.nclamp_ext(h) = meta.nclamp_ext(h) + nnz(k_ext);
      e5 = max(0, e5);
      for f = 1:nf
        habit_lut(ib, 2+(f-1)*9+(t-1)*3+[1 2 3], h) = [e5(f); a5(f); g5(f)];
        gcorr_lut(ib, (f-1)*3+t, h) = g5c(f);
      end
    end
  end
end
% Rebuilding the original five nodes must preserve their optical data exactly.
old=load(fullfile(datadir,'habit_lut_L4.mat'));
assert(isequaln(habit_lut(:,1:2,:),old.habit_lut(:,1:2,:)));
for k=1:5
    j=find(freqs5==old.freqs5(k));assert(isscalar(j));
    a=habit_lut(:,2+(j-1)*9+(1:9),:);b=old.habit_lut(:,2+(k-1)*9+(1:9),:);
    fprintf('REBUILT_NODE %g abs=%g relative=%g\n',freqs5(j)/1e9,max(abs(a-b),[],'all'),max(abs(a-b)./max(abs(b),1e-300),[],'all'));
    raw_rebuild=struct('new',a,'old',b,'freq',freqs5(j));
    save(fullfile(proj,'scratch',sprintf('allfreq_rebuild_node_%d.mat',k)),'raw_rebuild');
    meta.raw_original_nodes_max_abs(k)=max(abs(a-b),[],'all');
    assert(meta.raw_original_nodes_max_abs(k)<=8*eps(max(1,max(abs(b),[],'all'))), ...
        'P3:RebuiltNodeChanged','Rebuilt legacy node differs beyond machine roundoff');
    % Keep original nodes byte-for-byte, including their original rounding.
    habit_lut(:,2+(j-1)*9+(1:9),:)=b;
    gcorr_lut(:,(j-1)*3+(1:3),:)=old.gcorr_lut(:,(k-1)*3+(1:3),:);
    assert(isequaln(habit_lut(:,2+(j-1)*9+(1:9),:),b));
end
meta.original_five_nodes_bitwise=true;
meta.source_hashes={};
for h=1:9
    for fn={'frequency','temperature','abs','ext','pha','Dmax','Dveq'}
        file=fullfile(srcbase,habits{h},[fn{1} '_data_ice.mat']);
        meta.source_hashes(end+1,:)={file,p3_file_md5(file)};
    end
end
meta.policy='linear SSD interpolation at requested frequencies; no frequency extrapolation; gcorr remains disabled';
save(fullfile(datadir,'habit_lut_allfreq_v1.mat'), 'habit_lut','gcorr_lut','meta','freqs5','Tgrid','habits','-v7.3');
fprintf('[保存] %s/habit_lut_allfreq_v1.mat (nbin=%s)\n', datadir, mat2str(meta.nbin));
L = struct('habit_lut',habit_lut,'gcorr_lut',gcorr_lut,'meta',meta);
end

function gc = g_forward_correct(z11, theta_cut_deg, nfit)
  angs = (0:180)'*pi/180;
  thc = theta_cut_deg*pi/180;
  ic = theta_cut_deg + 1;
  th = angs(1:nfit); zz = z11(1:nfit);
  if any(zz<=0), gc = nan; return; end
  lz = log(zz(:)); th2 = th(:).^2;
  p = polyfit(th2, lz, 1);
  b = -p(1); A = exp(p(2));
  if ~(b>0) || ~isfinite(b) || ~isfinite(A), gc = nan; return; end
  x = b*thc^2;
  I0g = A*(1-exp(-x))/(2*b);
  I1g = A*( (1-exp(-x))/(2*b) - (1-exp(-x)*(1+x))/(4*b^2) );
  tail_n = trapz(angs(ic:end), z11(ic:end).*cos(angs(ic:end)).*sin(angs(ic:end)));
  tail_d = trapz(angs(ic:end), z11(ic:end).*sin(angs(ic:end)));
  gc = (I1g + tail_n) / (I0g + tail_d);
end
