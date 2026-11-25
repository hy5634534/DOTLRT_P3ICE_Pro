% Authorized 15-scene cache-only enrichment. No RT, pool, MEX or LUT loading.
pdir='/home/heym/project/FY3G/DOTLRT_P3ICE_Pro';root=fileparts(mfilename('fullpath'));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','sealand'));
maxNumCompThreads(1);started=tic;
manifest=jsondecode(fileread(fullfile(root,'manifest.json')));
reports=cell(numel(manifest),1);
for k=1:numel(manifest)
    item=manifest(k);timer=tic;folder=fileparts(item.product);
    target=fullfile(folder,['P3_Atmos_' item.scene '.mat']);
    backup=fullfile(root,'before',item.scene);if ~isfolder(backup),mkdir(backup);end
    backup=fullfile(backup,['P3_Atmos_' item.scene '.mat']);
    assert(isfile(target),'P3:CacheMissing','Missing old cache: %s',target);
    if ~isfile(backup),copyfile(target,backup);end
    old=load(backup);before_fields=fieldnames(old);
    [updated,report]=p3_atmos_enrich(old,item.wrf);
    for j=1:numel(before_fields)
        name=before_fields{j};assert(isequaln(old.(name),updated.(name)),'P3:OldFieldChanged','Old field changed: %s',name);
    end
    temp=[target '.enriching.mat'];save(temp,'-struct','updated','-v7.3');
    clear updated;
    % Reload and integrate from the new MAT alone, with no further WRF access.
    check=load(temp);
    for j=1:numel(before_fields)
        name=before_fields{j};assert(isequaln(old.(name),check.(name)),'P3:SavedOldFieldChanged','Old field changed on disk');
    end
    maxabs=0;maxrel=0;
    for groups={'imag','sound'}
        suf=groups{1};rho=check.(['rho_dry_' suf]);dz=check.(['dz_' suf]);
        zi=check.(['z_interfaces_msl_' suf]);z=check.(['z_msl_' suf]);
        assert(isequaln(dz,diff(zi,1,3))&&isequaln(z,.5*(zi(:,:,1:end-1)+zi(:,:,2:end))));
        for fields={'QICE','QNICE','QIR','QIB'}
            name=fields{1};calculated=sum(check.([name '_raw_' suf]).*rho.*dz,3);
            saved=check.([name '_column_raw_' suf]);assert(isequaln(isfinite(calculated),isfinite(saved)));
            valid=isfinite(saved);d=abs(calculated(valid)-saved(valid));
            if ~isempty(d)
                maxabs=max(maxabs,max(d));maxrel=max(maxrel,max(d./max(abs(saved(valid)),realmin)));
            end
            assert(isequaln(calculated,saved),'P3:ColumnReplay','Saved-only column replay differs');
        end
    end
    assert(strcmp(check.P3_metadata.schema,'p3_atmos_selfcontained_v2'));
    clear old check;
    [ok,msg]=movefile(temp,target,'f');assert(ok,'P3:Publish','%s',msg);
    report.scene=item.scene;report.old_fields_bitwise_equal=true;report.saved_only_integral_max_abs=maxabs;
    report.saved_only_integral_max_relative=maxrel;report.seconds=toc(timer);reports{k}=report;
    fid=fopen(fullfile(root,sprintf('scene_%02d.json',k)),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
    fprintf('P3_SCENE_PASS %d/%d %s legacy_delta=%.17g stored_integral_delta=%.17g seconds=%.1f\n', ...
        k,numel(manifest),item.scene,report.max_legacy_convolution_difference,maxabs,report.seconds);
end
report=struct('passed',true,'scenes',numel(manifest),'RT_calls',0,'workers',0,'seconds',toc(started),'reports',{reports});
fid=fopen(fullfile(root,'rebuild_validation.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('P3_REBUILD_PASS scenes=%d RT=0 workers=0 seconds=%.1f\n',numel(manifest),report.seconds);
