function report=test_liquid_input_scene(stage,output)
% Read-only input audit; no RT, no scene cache, no modified WRF fields.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'tests'));
q=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F');D=q.F.D;
h=dir(fullfile(fileparts(D.wrf),'FY3G*.HDF'));assert(numel(h)==1);h=fullfile(h.folder,h.name);
groups=cell(1,2);
for g=1:2
    lat=double(h5read(h,sprintf('/S%d/Geolocation/Latitude',g)));lat=lat(:,1151:1250);
    lon=double(h5read(h,sprintf('/S%d/Geolocation/Longitude',g)));lon=lon(:,1151:1250);
    A=p3_scene_wrf_pixels(D,lat(:),lon(:));np=numel(lat);
    vd=reshape(A.ap{4},np,59);qv=reshape(A.ap{5},np,59);qr=reshape(A.ap{8},np,59);
    rho=vd./qv/1000;bad=~isfinite(rho)|rho<=0;
    wr=reshape(WRFdata_quality_control(reshape(vd.*qr./qv,np,1,59)),np,59);
    assert(all(isfinite(wr(:)))&&all(wr(:)>=0));
    valid=~A.outside;bad=bad&valid;
    ix=find(any(bad,2));sample=unique([ix(1:min(3,numel(ix)));sub2ind(size(lat),[1;260;268],[34;34;34])]);
    s=struct('group',g,'invalid_density_layers',nnz(bad),'affected_columns',nnz(any(bad,2)), ...
        'zero_vapor_layers',nnz(bad&qv==0&vd==0),'negative_density_layers',nnz(bad&rho<0), ...
        'zero_density_layers',nnz(bad&rho==0),'nonfinite_density_layers',nnz(bad&~isfinite(rho)), ...
        'nonpositive_qv_layers',nnz(bad&qv<=0), ...
        'invalid_density_positive_rain_layers',nnz(bad&wr>0),'sample_linear_indices',sample');
    tasks=cell(numel(sample),1);
    for j=1:numel(sample)
        i=sample(j);ap=A.ap;
        a=DOTLRT_atmosphere_inputs(D.scene,D.slc,ap{2}(i,:,:),ap{4}(i,:,:),ap{5}(i,:,:),ap{6}(i,:,:),ap{7}(i,:,:), ...
            ap{9}(i,:,:),ap{10}(i,:,:),ap{22}(i,:,:),ap{8}(i,:,:),ap{11}(i,:,:),ap{1}(i,:,:),ap{14}(i), 'snow_sea',0);
        tasks{j}=struct('lat',lat(i),'lon',lon(i),'atm',reshape(a,60,9));
    end
    try
        [nr,audit]=liquid_psd_input(D,tasks);
        assert(strcmp(stage,'verify'),'Old helper unexpectedly passed');
        assert(audit.mass_mapping_relative_error<=1e-10);
        s.mass_mapping_relative_error=audit.mass_mapping_relative_error;s.helper_passed=true;
        for j=1:numel(tasks),liquid_psd_parameters(tasks{j}.atm,nr{j},'rain');end
    catch e
        if strcmp(stage,'verify'),rethrow(e);end
        s.helper_passed=false;s.error=e.message;s.error_identifier=e.identifier;
    end
    groups{g}=s;clear A tasks ap
end
report=struct('stage',stage,'groups',{groups},'RT_calls',0,'workers',0);
fid=fopen(output,'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('LIQUID_INPUT_SCENE_%s invalid_layers=%d invalid_positive_rain=%d RT_calls=0 workers=0\n', ...
    upper(stage),sum(cellfun(@(s)s.invalid_density_layers,groups)),sum(cellfun(@(s)s.invalid_density_positive_rain_layers,groups)));
end
