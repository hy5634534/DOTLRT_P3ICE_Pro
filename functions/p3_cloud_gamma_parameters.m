function [L,error]=p3_cloud_gamma_parameters(atm)
% Radius PSD: k0*(r/a0)^2*exp(-r/a0); mass-normalized cloud, original rain.
assert(isequal(size(atm),[60 9]));
wc=atm(:,5);assert(all(isfinite(wc)&wc>=0),'P3:CloudMass','Invalid cloud water content');
L=zeros(60,4);ix=find(wc>0);ix(ix==1)=[];
a0=1000/(2*213000);
k0=wc(ix)/(4*pi/3*1e-3*a0^4*gamma(6));
L(ix,3:4)=[k0 repmat(a0,numel(ix),1)];
mass=4*pi/3*1e-3*k0*a0^4*gamma(6);
error=max([0;abs(mass-wc(ix))./wc(ix)]);
assert(error<=1e-12,'P3:CloudMass','Cloud Gamma mass does not close');
end
