function product=p3_sealand_product(product,fields,reasons,identity)
% Add diagnostics; existing global OMB and beam definitions are unchanged.
product.invalid_reason=reasons;
product.invalid_reason_flags=struct('raw_range',1,'scan_QA',2,'geometry',4, ...
    'unsupported_or_missing_surface',8,'atlas_missing',16,'atlas_nonphysical',32, ...
    'atmosphere_or_vertical',64,'RT_failure',128,'beam_support',256,'not_requested',512);
product.surface_states=fields;
product.meta_out.surface_model=identity;
product.meta_out.ocean_surface_model='Inherited FASTEM-6 calcemis; unchanged ocean arithmetic';
product.meta_out.land_emissivity_layout='surface_states{group}.emissivity_v/h: land_index by frequencies_GHz by angles_deg; dimensionless';
product.meta_out.frequency_note='CH1/2 corrected to official 10.65 GHz. Other channel centers and sidebands match NSMC MWRI-RM specifications. CH23 retains frozen 165.5 GHz ice-optics nodes; gas absorption and surface use 164.75/166.25 GHz.';
product.meta_out.surface_type_codes=struct('unknown',0,'ocean',1,'land',2,'sea_ice',3,'inland_water',4);
product.meta_out.angular_extension=struct('official_code_retained',true,'readme_limit_deg',60, ...
    'table_angles_deg',0:10:80,'extended_angles_deg',[70 80], ...
    'warning','Readme documents 0--60 deg; unmodified official interpolator evaluated at 70/80 deg by explicit user approval');
product.meta_out.surface_temperature_note='WRF TSK; effective microwave emission temperature over snow/vegetation remains a scientific limitation';
product.meta_out.geometry_note='Horizontal local surface; land heights and observer height expressed AGL; no slope or BRDF corrections';
summary=struct();
for ch=product.meta_out.channels
    g=1+(ch>10);B=fields{g};ix=sub2ind(B.grid_shape,B.pixels(:,1),B.pixels(:,2));
    if g==1,obs=product.TA_MWRI_imag(:,:,ch);else,obs=product.TA_MWRI_sound(:,:,ch-10);end
    sim=product.TbMap(:,:,ch);valid=logical(product.valid_mask(:,:,ch));raw=product.valid_mask_raw(:,:,ch);
    groups={B.Q.type==1,B.Q.type==2,B.Q.type==2&B.Q.snow_present};names={'ocean','land_all','snow_land'};
    for j=1:3
        ind=ix(groups{j});v=ind(valid(ind));d=obs(v)-sim(v);
        entry=struct('selected_pixels',numel(ind),'raw_valid',nnz(raw(ind)),'valid',numel(v), ...
            'bias_OMB',NaN,'rmse_OMB',NaN);
        if ~isempty(v),entry.bias_OMB=mean(d);entry.rmse_OMB=sqrt(mean(d.^2));end
        summary.(sprintf('ch%d',ch)).(names{j})=entry;
    end
end
product.meta_out.surface_statistics=summary;
end
