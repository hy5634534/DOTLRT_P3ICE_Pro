function [S,Q]=p3_sealand_scene(D,W,Lat,Lon,pixels,dataset)
% In-memory S2 view, using the same mapping as p3_scene_atmosphere.
pixels=unique(pixels,'rows');ix=sub2ind(size(Lat),pixels(:,1),pixels(:,2));
[A,atm,Q]=p3_sealand_inputs(D,W,Lat(ix),Lon(ix),dataset);ap=A.ap;
nf=size(Lat,1);nl=size(Lat,2);atmi=nan(nf*nl,60,9);atmi(ix,:,:)=reshape(atm,numel(ix),60,9);
full=cell(1,22);
for k=[1 2 4:14 16 19 22]
    nz=size(ap{k},3);v=nan(nf*nl,nz);v(ix,:)=reshape(ap{k},numel(ix),nz);full{k}=reshape(v,nf,nl,nz);
end
full{20}=ap{20};outside=true(nf,nl);outside(ix)=A.outside;
S=struct('atmosphere_inputs',reshape(atmi,nf,nl,60,9),'atmos_param',{full}, ...
    'outside',outside,'thermodynamic_source',A.thermodynamic_source);
end
