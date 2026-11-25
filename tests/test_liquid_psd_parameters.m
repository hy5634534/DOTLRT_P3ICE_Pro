function report=test_liquid_psd_parameters()
% Independent quadrature verifies number/mass closure and diameter/radius conversion.
a=zeros(60,9);a(2:5,5)=logspace(-5,0,4);a(2:5,6)=[1e-4 .01 1 10];
n=zeros(60,1);n(2:5)=[1e-12 100 1e5 1e20];
[base,~]=liquid_psd_parameters(a,n,'control');assert(~any(base(:)));
[rain,rr]=liquid_psd_parameters(a,n,'rain');assert(numel(rr.limited_layers)==2);
[cloud,cr]=liquid_psd_parameters(a,n,'cloud');assert(~any(rain(:,3:4),'all')&&~any(cloud(:,1:2),'all'));
err=0;
for pair={rain,cloud}
    x=pair{1};isc=isequal(x,cloud);p=2*isc;col=1+2*isc;
    for i=2:5
        k=x(i,col);s=x(i,col+1);
        m=4*pi/3*1e-3*k*s^4*integral(@(u)u.^(p+3).*exp(-u),0,Inf,'RelTol',1e-12,'AbsTol',1e-12);
        target=a(i,6-isc);err=max(err,abs(m-target)/target);
        if ~isc
            number=k*s*integral(@(u)exp(-u),0,Inf,'RelTol',1e-12,'AbsTol',1e-12);
            assert(abs(number-rr.number_after(i))/rr.number_after(i)<1e-12);
        end
    end
end
assert(err<1e-12);
assert(abs(1000/(2*cloud(2,4))-213000)<1e-8);
bad=n;bad(3)=0;caught=false;
try
    liquid_psd_parameters(a,bad,'rain');
catch e
    caught=strcmp(e.identifier,'P3:RainNumber');
end
assert(caught,'Missing rain number must not silently fall back');
report=struct('passed',true,'quadrature_mass_relative_error',err,'rain_mass_relative_error',rr.mass_relative_error, ...
    'cloud_mass_relative_error',cr.mass_relative_error,'limiter_cases',numel(rr.limited_layers),'invalid_number_rejected',caught);
fprintf('LIQUID_PSD_PARAMETERS_PASS mass_rel=%.12g <=1e-12 limiters=2 invalid_number_rejected=1\n',err);
end
