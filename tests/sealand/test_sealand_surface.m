function report=test_sealand_surface()
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'functions','sealand'));
[lat,lon]=meshgrid(0:2,10:12);
W=struct('lat',lat,'lon',lon,'LANDMASK',[0 1 1;0 1 1;0 1 1], ...
    'SEAICE',zeros(3),'HGT',100*ones(3),'LU_INDEX',[17 1 1;17 1 1;17 21 1], ...
    'snow',[0 0 1;0 0 0;0 0 0],'snow_source','synthetic','water',17,'lake',21);
W.SEAICE(2,1)=1;
Q=p3_sealand_classify(W,[0;1;2;0;1;10],[10;10;10;11;12;10]);
assert(isequal(Q.type(:)',uint8([1 2 2 3 4 0])),'Classification mismatch');
assert(Q.snow_present(3)&&~Q.snow_present(2)&&~Q.valid(4)&&~Q.valid(5)&&~Q.valid(6));
a=zeros(2,1,60,9);z=reshape((0:59)',1,1,60);
a(:,:,:,1)=repmat(z,2,1,1);a(:,:,:,2)=repmat(reshape(linspace(1000,1,60),1,1,60),2,1,1);a(:,:,:,3)=280;
a(2,1,2:end,1)=a(2,1,2:end,1)+.1;
P=struct('type',uint8([1;2]),'height_m',[0;100]);
[b,ok]=p3_sealand_atmosphere(a,P);
assert(all(ok)&&isequal(b(1,:,:,:),a(1,:,:,:))&&max(abs(squeeze(b(2,1,:,1))-(0:59)'))<1e-12);
a(2,1,2,1)=.01;[~,ok]=p3_sealand_atmosphere(a,P);assert(~ok(2),'Reject below-ground levels');
root=fullfile(pdir,'data','telsem2_v1');identity=p3_sealand_telsem('identity',root);
q=[9 -30 302 30 15;1 40 -100 10.65 50;1 40 -100 165.5 50; ...
   2 40 -100 19 0;1 40 260 19 60;1 40 -100 190.31 50];
[e,status]=p3_sealand_telsem('query',root,q);assert(all(status==0)&&all(e(:)>0&e(:)<=1));
[e2,s]=p3_sealand_telsem('query',root,[1 40 -100 19 50;1 40 260 19 50;1 0 -140 89 50;1 90 0 19 30;1 40 -100 9 30]);
assert(isequal(e2(1,:),e2(2,:))&&all(s(1:2)==0)&&s(3)==1&&all(s(4:5)==3));
folder=tempname(fullfile(pdir,'scratch'));mkdir(folder);guard=onCleanup(@()rmdir(folder,'s'));
src=fullfile(pdir,'tools','sealand','telsem_reference.f90');exe=fullfile(folder,'reference');
cmd=sprintf('gfortran -O2 -fcheck=bounds -ffree-line-length-none -J"%s" "%s" "%s" -o "%s" > "%s" 2>&1', ...
    folder,fullfile(root,'telsem2','mod_mwatlas_m2.F90'),src,exe,fullfile(folder,'build.log'));
[code,~]=system(cmd);assert(code==0,fileread(fullfile(folder,'build.log')));
fid=fopen(fullfile(folder,'query'),'w');fprintf(fid,'%d\n',size(q,1));fprintf(fid,'%.0f %.17g %.17g %.17g %.17g\n',q.');fclose(fid);
[code,~]=system(sprintf('"%s" "%s" "%s" "%s" > "%s" 2>&1',exe,root,fullfile(folder,'query'),fullfile(folder,'answer'),fullfile(folder,'run.log')));assert(code==0);
r=readmatrix(fullfile(folder,'answer'),'FileType','text');delta=max(abs(r(:)-e(:)));assert(delta<=1e-10);
report=struct('classification',true,'land_height_and_ocean_unchanged',true,'invalid_and_missing_rejected',true, ...
    'months',[1 2 9],'max_emissivity_difference',delta,'atlas_identity',identity,'angular_range_tested_deg',[0 60]);
fid=fopen(fullfile(pdir,'logs','sealand_20261103','surface_unit.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEALAND_SURFACE_UNIT_PASS max_emissivity_difference=%.17g\n',delta);
end
