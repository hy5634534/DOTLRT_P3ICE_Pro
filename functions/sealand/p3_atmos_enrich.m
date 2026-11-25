function [S,report]=p3_atmos_enrich(S,wrf)
% Self-contained native WRF scan-column diagnostics; never changes RT inputs.
% Historical convolved fields in S are preserved exactly.
assert(isfile(wrf),'P3:AtmosWRF','WRF source missing: %s',wrf);
groups={'imag','sound'};present=false(1,2);targets=[];ranges=cell(1,2);shapes=cell(1,2);
for g=1:2
    suf=groups{g};present(g)=isfield(S,['Lat_' suf]);
    if ~present(g),continue;end
    lat=S.(['Lat_' suf]);lon=S.(['Long_' suf]);
    assert(isequal(size(lat),size(lon))&&all(isfinite(lat(:)))&&all(isfinite(lon(:))));
    ranges{g}=size(targets,1)+(1:numel(lat));shapes{g}=size(lat);
    targets=[targets;lat(:) lon(:)]; %#ok<AGROW>
end
assert(~isempty(targets));
XLAT=double(ncread(wrf,'XLAT'));XLONG=double(ncread(wrf,'XLONG'));
ref=XLONG(1);XLONG=ref+mod(XLONG-ref+180,360)-180;
targets(:,2)=ref+mod(targets(:,2)-ref+180,360)-180;
F=[];
try,interp2(XLAT,XLONG,zeros(size(XLAT)),targets(1,1),targets(1,2),'linear');
catch,F=scatteredInterpolant(XLAT(:),XLONG(:),zeros(numel(XLAT),1),'linear','none');end
P=double(ncread(wrf,'P'))+double(ncread(wrf,'PB'));
T=(double(ncread(wrf,'T'))+300).*(P/100000).^(287/1004.5);
QV=double(ncread(wrf,'QVAPOR'));
rho=P./(287*T.*(1+QV/.622));clear P T QV;
put('rho_dry',project(rho));clear rho;
Z=(double(ncread(wrf,'PH'))+double(ncread(wrf,'PHB')))/9.81;
assert(size(Z,3)==60,'P3:AtmosLayers','Expected 60 WRF interfaces');
assert(all(diff(Z,1,3)>0,'all'),'P3:AtmosHeight','Nonpositive native layer thickness');
put('z_interfaces_msl',project(Z));clear Z;
for g=find(present)
    suf=groups{g};zi=S.(['z_interfaces_msl_' suf]);
    S.(['dz_' suf])=diff(zi,1,3);
    S.(['z_msl_' suf])=.5*(zi(:,:,1:end-1)+zi(:,:,2:end));
end
names={'QICE','QNICE','QIR','QIB'};oldnames={'PICE','PNICE','QIR','QIB'};
report=struct('max_legacy_convolution_difference',0,'groups',struct());
for k=1:4
    field=double(ncread(wrf,names{k}));assert(size(field,3)==59);
    put([names{k} '_raw'],project(field));clear field;
    for g=find(present)
        suf=groups{g};raw=S.([names{k} '_raw_' suf]);
        fwhm=[5 8];if g==2,fwhm=[4 7];end
        old=S.([oldnames{k} '_' suf]);replayed=beam(raw,fwhm);
        assert(isequal(isfinite(old),isfinite(replayed)),'P3:AtmosMask','Legacy mask differs: %s %s',names{k},suf);
        valid=isfinite(old);delta=max(abs(old(valid)-replayed(valid)),[],'all');
        if isempty(delta),delta=0;end
        scale=max(abs(old(valid)),[],'all');if isempty(scale),scale=0;end
        assert(delta<=1e-12*max(scale,realmin),'P3:AtmosReplay','Legacy field differs: %s %s %.17g',names{k},suf,delta);
        report.max_legacy_convolution_difference=max(report.max_legacy_convolution_difference,delta);
        rho=S.(['rho_dry_' suf]);dz=S.(['dz_' suf]);
        column=sum(raw.*rho.*dz,3); % No omitnan: an incomplete column stays invalid.
        S.([names{k} '_column_raw_' suf])=column;
        S.([names{k} '_column_' suf])=beam(column,fwhm);
    end
end
for g=find(present)
    suf=groups{g};rho=S.(['rho_dry_' suf]);dz=S.(['dz_' suf]);
    valid=isfinite(rho)&isfinite(dz);
    assert(all(rho(valid)>0)&&all(dz(valid)>0));
    ice=S.(['QICE_raw_' suf]);rime=S.(['QIR_raw_' suf]);
    valid=isfinite(ice)&isfinite(rime);excess=rime-ice;
    % Retain source roundoff/violations as diagnostics; never clip WRF values.
    S.(['rime_excess_flag_' suf])=valid&excess>0;
    e=excess(valid);if isempty(e),maxexcess=0;else,maxexcess=max(0,max(e));end
    report.groups.(suf)=struct('shape',size(rho),'valid_columns',nnz(isfinite(S.(['QICE_column_raw_' suf]))), ...
        'rime_excess_points',nnz(valid&excess>0),'rime_excess_max_kg_perkgdry',maxexcess);
end
S.P3_metadata=struct('schema','p3_atmos_selfcontained_v2','wrf_source',wrf, ...
    'wrf_md5',p3_file_md5(wrf),'array_order','FOV,scanline,level; levels bottom to top', ...
    'raw_fields','QICE_raw,QNICE_raw,QIR_raw,QIB_raw: horizontally interpolated WRF mixing ratios, no footprint convolution', ...
    'legacy_fields','PICE,PNICE,QIR,QIB: historical footprint-convolved mixing ratios; preserved unchanged', ...
    'density','rho_dry: dry-air density, kg m^-3; NOT moist-air density', ...
    'mass_units','QICE/QIR mixing ratios: kg kg_dry^-1; column: kg m^-2', ...
    'number_units','QNICE: particles kg_dry^-1; column: particles m^-2', ...
    'volume_units','QIB: m^3 kg_dry^-1; column: m^3 m^-2', ...
    'height_units','dz,z_msl,z_interfaces_msl: m; geopotential height PH+PHB divided by 9.81, not geometric height', ...
    'column_definition','*_column_raw=sum(*_raw.*rho_dry.*dz,3); interpolate profiles before integration; WRF surface to model top', ...
    'column_footprint','*_column=Gaussian footprint convolution of *_column_raw; never multiply legacy convolved q by native rho*dz', ...
    'native_grid_difference','Not equivalent to integrating on native WRF grid before horizontal interpolation; not RT-regridded labels', ...
    'source_quality','rime_excess_flag marks QIR_raw>QICE_raw; source values retained, no clipping or correction', ...
    'spacing_km',[2.20 11.64],'fwhm_imag_km',[5 8],'fwhm_sound_km',[4 7], ...
    'constants',struct('Rd',287,'Cp',1004.5,'epsilon',.622,'gravity',9.81));

    function out=project(field)
        nz=size(field,3);out=nan(size(targets,1),nz);
        for z=1:nz
            if isempty(F),v=interp2(XLAT,XLONG,field(:,:,z),targets(:,1),targets(:,2),'linear');
            else,vv=field(:,:,z);F.Values=vv(:);v=F(targets(:,1),targets(:,2));end
            out(:,z)=v(:);
        end
    end
    function put(name,value)
        for gg=find(present)
            S.([name '_' groups{gg}])=reshape(value(ranges{gg},:),[shapes{gg} size(value,2)]);
        end
    end
end

function out=beam(field,fwhm)
% Identical to the frozen SeaLand P3-cache footprint arithmetic.
sigma=fwhm./(2.355*[2.20 11.64]);radius=max(1,floor(4*sigma+0.5));
x=(-radius(1):radius(1))';y=-radius(2):radius(2);
ka=exp(-x.^2/(2*sigma(1)^2));ka=ka/sum(ka);
kb=exp(-y.^2/(2*sigma(2)^2));kb=kb/sum(kb);kernel=ka*kb;
[nr,nc,nl]=size(field);ir=[ones(1,radius(1)),1:nr,nr*ones(1,radius(1))];
ic=[ones(1,radius(2)),1:nc,nc*ones(1,radius(2))];out=nan(nr,nc,nl);
for l=1:nl
    f=field(:,:,l);valid=isfinite(f);if ~any(valid(:)),continue;end
    v=f;v(~valid)=0;w=conv2(double(valid(ir,ic)),kernel,'valid');
    tmp=conv2(v(ir,ic),kernel,'valid')./max(w,realmin);tmp(~valid)=NaN;out(:,:,l)=tmp;
end
end
