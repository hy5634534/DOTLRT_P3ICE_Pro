function s=p3_sealand_pixel(B,fov,line,frequencies)
k=double(B.index(fov,line));assert(k>0,'SeaLand:SurfacePixel','Missing prepared surface pixel');
s=struct('type',B.Q.type(k),'valid',B.Q.valid(k),'reason',B.Q.reason{k}, ...
    'height_m',B.Q.height_m(k),'month',B.months(k),'coastal',B.Q.coastal(k), ...
    'snow_present',B.Q.snow_present(k),'identity',B.identity,'table',[],'angle_extension',false);
if s.type==2&&s.valid
    [found,j]=ismember(frequencies,B.frequencies);assert(all(found));
    ev=reshape(B.emissivity_v(double(B.land_index(k)),j,:),numel(j),9);
    eh=reshape(B.emissivity_h(double(B.land_index(k)),j,:),numel(j),9);
    s.table=permute(cat(3,repmat(0:10:80,numel(j),1),1-ev,1-eh),[2 3 1]);
    s.angle_extension=true;
end
end
