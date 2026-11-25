function [L,report]=liquid_psd_parameters(atm,nrain,mode)
% Test-only radius PSD n(r_mm)=k0*(r_mm/a0_mm)^p*exp(-r_mm/a0_mm).
% Columns sent to the candidate: rain k0,a0; cloud k0,a0. Zero pairs keep baseline.
assert(isequal(size(atm),[60 9])&&isequal(size(nrain),[60 1]));
assert(ismember(mode,{'control','rain','cloud','joint'}),'P3:LiquidMode','Unknown liquid PSD mode');
if strcmp(mode,'joint')
    [rain,report]=liquid_psd_parameters(atm,nrain,'rain');
    [cloud,cr]=liquid_psd_parameters(atm,nrain,'cloud');
    L=[rain(:,1:2) cloud(:,3:4)];report.mode=mode;
    report.rain_mass_relative_error=report.mass_relative_error;
    report.cloud_mass_relative_error=cr.mass_relative_error;
    report.mass_relative_error=max(report.mass_relative_error,cr.mass_relative_error);
    return
end
wc=atm(:,5);wr=atm(:,6);L=zeros(60,4);
assert(all(isfinite([wc;wr]))&&all([wc;wr]>=0),'P3:LiquidMass','Invalid liquid content');
report=struct('mode',mode,'mass_relative_error',0,'number_relative_error',0, ...
    'limited_layers',[],'number_before',nrain,'number_after',nrain,'lambda',zeros(60,1));
if strcmp(mode,'rain')
    ix=find(wr>0);ix(ix==1)=[];
    assert(all(isfinite(nrain(ix))&nrain(ix)>0),'P3:RainNumber','Positive rain requires positive finite QNRAIN');
    lam=(pi*1000*nrain(ix)./(wr(ix)/1000)).^(1/3);
    % Official WRF v4.5 get_rain_dsd2: mu_r=0, mean diameter 10 um--2 mm.
    limited=max(500,min(1e5,lam));
    report.limited_layers=ix(limited~=lam);
    n_after=(wr(ix)/1000).*limited.^3/(pi*1000);
    a0=1000./(2*limited);k0=n_after./a0;
    L(ix,1:2)=[k0 a0];report.lambda(ix)=limited;report.number_after(ix)=n_after;
    m=4*pi/3*1e-3*k0.*a0.^4*gamma(4); % g m^-3, rho_water=1e-3 g mm^-3
    report.mass_relative_error=max([0;abs(m-wr(ix))./wr(ix)]);
    report.number_relative_error=max([0;abs(k0.*a0-n_after)./n_after]);
elseif strcmp(mode,'cloud')
    ix=find(wc>0);ix(ix==1)=[];a0=1000/(2*213000);
    k0=wc(ix)/(4*pi/3*1e-3*a0^4*gamma(6));
    L(ix,3:4)=[k0 repmat(a0,numel(ix),1)];
    m=4*pi/3*1e-3*k0*a0^4*gamma(6);
    report.mass_relative_error=max([0;abs(m-wc(ix))./wc(ix)]);
end
assert(report.mass_relative_error<=1e-12&&report.number_relative_error<=1e-12);
end
