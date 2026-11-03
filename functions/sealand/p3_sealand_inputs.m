function [A,atm,Q]=p3_sealand_inputs(D,W,lat,lon,dataset)
% Reuse all original atmospheric arithmetic; salinity/wind validity is conditional.
Q=p3_sealand_classify(W,lat,lon);A=p3_sealand_wrf_pixels(D,lat,lon,Q);ap=A.ap;Q.skin_temperature=ap{14}(:);
invalid=false(numel(lat),1);
for k=[1 2 4:11 14 22]
    invalid=invalid|any(~isfinite(reshape(ap{k},numel(lat),[])),2);
end
sea=Q.type==1;
invalid=invalid|sea&(~isfinite(ap{12}(:))|~isfinite(ap{13}(:))|~isfinite(ap{19}(:)));
atm=DOTLRT_atmosphere_inputs(D.scene,D.slc,ap{2},ap{4},ap{5},ap{6},ap{7},ap{9},ap{10},ap{22},ap{8},ap{11},ap{1},ap{14},dataset,0);
[atm,vertical,why]=p3_sealand_atmosphere(atm,Q);
for k=find(~vertical(:))',Q.reason{k}=why{k};end
bad=invalid&cellfun(@isempty,Q.reason);Q.reason(bad)={'invalid_atmospheric_or_required_ocean_input'};
A.outside=invalid|~vertical|~Q.valid;Q.valid=~A.outside;
end
