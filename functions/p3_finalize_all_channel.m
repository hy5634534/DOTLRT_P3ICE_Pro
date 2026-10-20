function [tb,valid,bias,rmse,beam]=p3_finalize_all_channel(raw,obs,raw_valid,ch,apply_beam)
% Final products share one mask and one brightness field.
% Grid axes are explicitly [FOV, scanline]. Retain the legacy effective
% index-axis Gaussian widths/spacing; these are a footprint approximation,
% not a reconstruction of the measured antenna pattern or scan orientation.
valid=logical(raw_valid)&isfinite(raw)&isfinite(obs);
tb=raw;tb(~valid)=NaN;
beam=struct('applied',logical(apply_beam),'axes',{{'FOV','scanline'}}, ...
    'spacing_km',[2.20 11.64],'fwhm_on_grid_axes_km',[],'min_support',0.99, ...
    'note','Legacy index-axis footprint approximation; normalized valid weights; invalid centers retained');
if apply_beam
    validateattributes(ch,{'numeric'},{'scalar','integer','>=',1,'<=',26});
    % Same footprint groups as vendor/DOTLRT_MWRI_beam_convolve.m.
    groups=[1 2 21 35;3 4 14 23;5 6 13 21;7 8 9 15;9 10 5 8; ...
        11 18 7 11;19 22 4 7;23 23 4 6;24 26 4 7];
    g=find(ch>=groups(:,1)&ch<=groups(:,2),1);fwhm=groups(g,3:4);
    beam.fwhm_on_grid_axes_km=fwhm;
    sigma=fwhm./(2.355*beam.spacing_km);
    radius=max(1,floor(4*sigma+0.5));
    x=(-radius(1):radius(1))'; y=-radius(2):radius(2);
    ka=exp(-x.^2/(2*sigma(1)^2));ka=ka/sum(ka);
    kb=exp(-y.^2/(2*sigma(2)^2));kb=kb/sum(kb);kernel=ka*kb;
    [nr,nc]=size(raw);
    ir=[ones(1,radius(1)),1:nr,nr*ones(1,radius(1))];
    ic=[ones(1,radius(2)),1:nc,nc*ones(1,radius(2))];
    v=raw;v(~valid)=0;
    weight=conv2(double(valid(ir,ic)),kernel,'valid');
    tb=conv2(v(ir,ic),kernel,'valid')./max(weight,realmin);
    valid=valid & weight>=beam.min_support-1e-12 & isfinite(tb);
    tb(~valid)=NaN;
end
if any(valid(:))
    d=obs(valid)-tb(valid);bias=mean(d);rmse=sqrt(mean(d.^2));
else
    bias=NaN;rmse=NaN;
end
end
