function [ch,cr,cc,fl,mn,m2v,dm,dhi,Dcr,m4tot]=p3_seg4_select_layer_cached(Fr,rr,mu,lam,n0,HL,meta, ...
    THR_COV,THR_MPSD,TIE_REL,dd)
% 单层候选 + 冻结规则选择 (生产等效网格, 任意 dd 供加密检查)
cs=0.0121; Dth=(pi*900/(6*cs))^(1/(1.9-3));
dmin=2e-6; dmax=0.08; eps=1e-300;
ch=[]; cr=NaN; cc=NaN; fl=NaN; mn=Inf; m2v=NaN; dm=NaN; dhi=NaN; Dcr=NaN; m4tot=NaN;
[~,Dgr,Dcr,cgp,c4,d4]=regp(Fr,rr);
if Dcr>=dmax, return; end
dm=(mu+1)/lam; dlo=max(dmin,dm/50); dhi=min(dmax,dm*50);
if dhi<=dlo, dhi=dlo*2; end
if dhi<=Dcr, return; end
ilo=max(1,ceil(dlo/dd)); ihi=ceil(dhi/dd);
ib=(ilo:ihi)'; d1=(ib-0.5)*dd;
persistent caches
if isempty(caches),caches={};end
hit=0;
for kcache=1:numel(caches)
 if caches{kcache}.dd==dd && caches{kcache}.last>=ihi && isequaln(caches{kcache}.HL,HL) && isequaln(caches{kcache}.nbin,meta.nbin)
  hit=kcache;break;
 end
end
if hit==0
 grid=((1:max(ceil(.08/dd),ihi))'-.5)*dd;
 massH=zeros(numel(grid),size(HL,3));
 for hcache=1:size(HL,3)
  nb=meta.nbin(hcache);
  cv=grid>=HL(1,1,hcache)&grid<=HL(nb,1,hcache);
  dv=loginterp(HL(1:nb,1,hcache),HL(1:nb,2,hcache),grid(cv));
  massH(cv,hcache)=917*pi/6*dv.^3;
 end
 if numel(caches)>=8,caches=caches(end-6:end);end
 caches{end+1}=struct('nbin',meta.nbin,'dd',dd,'last',numel(grid),'HL',HL,'massH',massH);
 volume=(pi/6)*grid.^3;
 caches{end}.volume=volume;
 caches{end}.rhoH=massH./volume;
 hit=numel(caches);
end
massH=caches{hit}.massH;
volume=caches{hit}.volume(ib);
rhoHgrid=caches{hit}.rhoH;

mP=massP3(d1,Fr,rr,Dth,Dgr,Dcr,cgp,c4,d4);
nw=n0.*d1.^mu.*exp(-lam*d1)*dd;
weights=mP.*nw;
rhoPgrid=mP./volume;
s4=d1>Dcr;
m4tot=sum(mP(s4).*nw(s4));
if m4tot<=0, ch=[]; return; end
cand=[];
for h=1:size(HL,3)
  nb=meta.nbin(h);
  cov=s4 & d1>=HL(1,1,h) & d1<=HL(nb,1,h);
  mc=sum(mP(cov).*nw(cov));
  if mc<=0, continue; end
  cf=mc/m4tot;
  % Same eligibility rule as q below; rejected candidates never affect outputs.
  if ~(cf>=THR_COV),continue;end
  mH=massH(ib(cov),h);
  rv=m4tot/max(sum(mH.*nw(cov))+sum(mP(s4&~cov).*nw(s4&~cov)),eps);
  rhoP=rhoPgrid(cov);rhoH=rhoHgrid(ib(cov),h);
  w=weights(cov);
  Mp=sqrt(sum((rhoH-rhoP).^2.*w)/sum(w))/(sum(rhoP.*w)/sum(w));
  cand(end+1,:)=[h cf rv Mp]; %#ok<AGROW>
end
if isempty(cand), ch=[]; return; end
q=cand(cand(:,2)>=THR_COV & isfinite(cand(:,4)),:);
if isempty(q), ch=[]; return; end
[mn,j]=min(q(:,4));
sel=find(abs(q(:,4)-mn)<=max(TIE_REL*max(abs(mn),1e-30),1e-9));
if numel(sel)>1
  [~,j2]=min(abs(q(sel,3)-1));
  sel2=sel(abs(abs(q(sel,3)-1)-abs(q(sel(j2),3)-1))<1e-9);
  if numel(sel2)>1
    [~,j3]=max(q(sel2,2));
    sel3=sel2(abs(q(sel2,2)-q(sel2(j3),2))<1e-9);
    [~,j4]=min(q(sel3,1)); j=sel3(j4);
  else, j=sel2(1); end
else, j=sel(1); end
ch=q(j,1); cr=q(j,3); cc=q(j,2); fl=double(mn>THR_MPSD);
q2=q; q2(j,:)=[];
if ~isempty(q2), m2v=min(q2(:,4)); end
end

function y=loginterp(xs,ys,xq)
y=zeros(size(xq));
[~,jb]=histc(log10(xq),log10(xs));
lo=jb<=0; hi=jb>=numel(xs);
jb=max(min(jb,numel(xs)-1),1);
uw=(log10(xq)-log10(xs(jb)))./(log10(xs(jb+1))-log10(xs(jb)));
uw=min(max(uw,0),1);
y=ys(jb).*(1-uw)+ys(jb+1).*uw;
y(lo)=ys(1); y(hi)=ys(end);
end

function m=massP3(D,Fr,rr,Dth,Dgr,Dcr,cgp,c4,d4)
m=zeros(size(D));
s1=D<=Dth; s2=D>Dth & D<=Dgr; s3=D>Dgr & D<=Dcr; s4=D>Dcr;
m(s1)=pi/6*900*D(s1).^3;
m(s2)=0.0121*D(s2).^1.9;
m(s3)=cgp*D(s3).^3;
m(s4)=c4*D(s4).^d4;
end

function [Dc1,Dc2,Dc3,cgp,c4,d4]=regp(Fr,rr)
Dc1=(pi*900/(6*0.0121))^(1/(1.9-3));
if Fr==0
  Dc2=1e6; Dc3=1e6; c4=0.0121; d4=1.9; cgp=rr*pi/6;
elseif Fr==1
  cgp=rr*pi/6; Dc2=(0.0121/cgp)^(1/(3-1.9)); Dc3=1e6; c4=cgp; d4=3;
else
  cgp0=rr*pi/6;
  for it=1:200
    Dg=(0.0121/cgp0)^(1/(3-1.9));
    Dc=((1+Fr/(1-Fr))*0.0121/cgp0)^(1/(3-1.9));
    rhodep=1/(Dc-Dg)*6*0.0121/(pi*(1.9-2))*(Dc^(1.9-2)-Dg^(1.9-2));
    cgp1=rr*pi/6*Fr+rhodep*(1-Fr)*pi/6;
    if abs((cgp1-cgp0)/cgp1)<0.01, cgp0=cgp1; break; end
    cgp0=cgp1;
  end
  cgp=cgp0; Dc2=(0.0121/cgp)^(1/(3-1.9));
  Dc3=((1+Fr/(1-Fr))*0.0121/cgp)^(1/(3-1.9));
  c4=0.0121*(1+Fr/(1-Fr)); d4=1.9;
end
end
