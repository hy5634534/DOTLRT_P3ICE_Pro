function [atm,ok,reason]=p3_sealand_atmosphere(atm,Q)
% The original helper labels MSL WRF heights AGL; shift only new land columns.
% Ocean columns remain byte-identical to the inherited input construction.
n=size(atm,1);ok=true(n,1);reason=repmat({''},n,1);
for k=1:n
    a=squeeze(atm(k,1,:,:));
    if Q.type(k)==2
        a(2:end,1)=a(2:end,1)-Q.height_m(k)/1000;
        atm(k,1,:,:)=reshape(a,1,1,60,9);
    end
    z=a(:,1);p=a(:,2);
    ok(k)=all(isfinite(a(:)))&&z(1)==0&&all(diff(z)>0)&&all(p>0)&&all(diff(p)<=0)&&a(1,3)>0;
    if ~ok(k),reason{k}='invalid_vertical_or_surface_temperature';end
end
end
