function code=p3_sealand_reason(t)
% Compact flags; unsupported surfaces are diagnostic invalids, not RT failures.
code=uint16(0);
if t.raw<-32766||t.raw>32766,code=bitor(code,uint16(1));end
if t.qav~=0,code=bitor(code,uint16(2));end
if ~isfinite(t.zen)||t.zen<0||t.zen>=90,code=bitor(code,uint16(4));end
s=t.surface;
if ~s.valid
    if strcmp(s.reason,'atlas_cell_missing'),bit=16;
    elseif strcmp(s.reason,'atlas_nonphysical_emissivity'),bit=32;
    elseif startsWith(s.reason,'invalid_'),bit=64;
    else,bit=8;end
    code=bitor(code,uint16(bit));
end
if ~t.ok&&code==0,code=uint16(64);end
end
