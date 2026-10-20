function key=p3_effective_ice_key(atm,p3in,ids,mode,sel)
% Canonicalize brightness inputs only. Diagnostics/Jacobians are never reused.
% GetProfile reads ice density from column 7, rows 2:nz.
if all(atm(2:end,7)==0)
    key=struct('kind','no_ice');return;
end
if strcmp(mode,'S1')
    key=struct('kind','soft_sphere','p3in',p3in);return;
end
fr=p3in(:,4);rho=p3in(:,5);rule=sel(2,:);
effective=repmat(fix(rule(6)),size(fr));
effective(rho>=rule(11))=fix(rule(7));
effective(fr<rule(5))=fix(rule(6));
effective(fr<rule(3))=fix(rule(4));
effective(fr<rule(9)|fr>rule(10))=fix(rule(8));
if strcmp(mode,'MPH'),use=ids>0;effective(use)=round(ids(use));end
% Ignore only levels for which GetProfile skips the ice-optics call entirely.
effective(1)=0;effective(atm(:,7)==0)=0;
key=struct('kind','habit','p3in',p3in,'seg4_effective',effective);
end
