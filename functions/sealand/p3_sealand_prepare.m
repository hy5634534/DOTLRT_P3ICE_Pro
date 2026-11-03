function B=p3_sealand_prepare(Q,Lat,Lon,times,pixels,frequencies,root,allow_angle_extension)
% Prepare frequency/angle tables once per group, before the RT worker loop.
ix=sub2ind(size(Lat),pixels(:,1),pixels(:,2));v=datevec(times(pixels(:,2)));months=v(:,2);
B=struct('pixels',pixels,'grid_shape',size(Lat),'Q',Q,'months',months, ...
    'frequencies',frequencies,'angles_deg',0:10:80,'identity',p3_sealand_telsem('identity',root), ...
    'index',zeros(size(Lat),'uint32'),'land_index',zeros(numel(ix),1,'uint32'), ...
    'emissivity_v',zeros(0,numel(frequencies),9),'emissivity_h',zeros(0,numel(frequencies),9), ...
    'angular_extension_confirmed',logical(allow_angle_extension));
B.index(ix)=uint32(1:numel(ix));land=find(Q.type==2&Q.valid);
if isempty(land),return;end
assert(allow_angle_extension,'SeaLand:AnglePolicy', ...
    'Official readme documents 0--60 deg; explicitly confirm the official 70/80 deg extension before land RT');
[p,f,a]=ndgrid(land,1:numel(frequencies),1:9);
query=[months(p(:)),Lat(ix(p(:))),Lon(ix(p(:))),reshape(frequencies(f(:)),[],1),10*(a(:)-1)];
[emis,status]=p3_sealand_telsem('query',root,query);
shape=[numel(land),numel(frequencies),9];
B.emissivity_v=reshape(emis(:,1),shape);B.emissivity_h=reshape(emis(:,2),shape);
status=reshape(status,shape);
B.land_index(land)=uint32(1:numel(land));
for j=1:numel(land)
    k=land(j);bad=squeeze(status(j,:,:));
    if any(bad(:)~=0)
        B.Q.valid(k)=false;
        if any(bad(:)==1),B.Q.reason{k}='atlas_cell_missing';
        elseif any(bad(:)==2),B.Q.reason{k}='atlas_nonphysical_emissivity';
        else,B.Q.reason{k}='atlas_query_invalid';end
    end
end
end
