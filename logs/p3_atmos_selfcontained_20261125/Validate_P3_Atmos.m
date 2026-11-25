pdir='/home/heym/project/FY3G/DOTLRT_P3ICE_Pro';root=fileparts(mfilename('fullpath'));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','sealand'));maxNumCompThreads(1);
f=[tempname(root) '.nc'];
[lat,lon]=meshgrid([0 1],[0 1]);
for item={'XLAT','XLONG'}
    name=item{1};nccreate(f,name,'Dimensions',{'x',2,'y',2},'Datatype','double');
    if strcmp(name,'XLAT'),ncwrite(f,name,lat);else,ncwrite(f,name,lon);end
end
names={'P','PB','T','QVAPOR','QICE','QNICE','QIR','QIB'};
values=[0 100000 0 .01 1e-4 1000 2e-5 5e-8];
for k=1:numel(names)
    nccreate(f,names{k},'Dimensions',{'x',2,'y',2,'level',59},'Datatype','double');
    ncwrite(f,names{k},ones(2,2,59)*values(k));
end
zi=repmat(reshape(500+(0:59)*100,1,1,60),2,2,1);
for item={'PH','PHB'}
    name=item{1};nccreate(f,name,'Dimensions',{'x',2,'y',2,'interface',60},'Datatype','double');
    if strcmp(name,'PH'),ncwrite(f,name,zi*9.81);else,ncwrite(f,name,zeros(size(zi)));end
end
S=struct();
for group={'imag','sound'}
    suf=group{1};S.(['Lat_' suf])=lat;S.(['Long_' suf])=lon;
    for k=1:4
        old={'PICE','PNICE','QIR','QIB'};S.([old{k} '_' suf])=ones(2,2,59)*values(k+4);
    end
end
[S,r]=p3_atmos_enrich(S,f);rho=100000/(287*300*(1+.01/.622));
for group={'imag','sound'}
    suf=group{1};assert(max(abs(S.(['rho_dry_' suf])-rho),[],'all')<1e-12);
    assert(max(abs(S.(['dz_' suf])-100),[],'all')<1e-10);
    for k=1:4
        name=names{k+4};v=S.([name '_column_raw_' suf]);expected=values(k+4)*rho*5900;
        assert(max(abs(v-expected),[],'all')<=1e-12*abs(expected));
    end
end
fprintf('SYNTHETIC_PASS rtol=1e-12 nonzero_surface=500m RT=0\n');
delete(f);
manifest=jsondecode(fileread(fullfile(root,'manifest.json')));m=manifest(1);
old=load(fullfile(fileparts(m.product),['P3_Atmos_' m.scene '.mat']));
[enriched,r]=p3_atmos_enrich(old,m.wrf);names=fieldnames(old);
for k=1:numel(names),assert(isequaln(old.(names{k}),enriched.(names{k})));end
save(fullfile(root,'first_scene_trial.mat'),'-struct','enriched','-v7.3');
fid=fopen(fullfile(root,'finite_validation.json'),'w');fprintf(fid,'%s',jsonencode(struct('passed',true,'RT_calls',0,'report',r)));fclose(fid);
fprintf('FINITE_PASS scene=%s original_fields_identical=1 replay_delta=%.17g RT=0\n',m.scene,r.max_legacy_convolution_difference);
