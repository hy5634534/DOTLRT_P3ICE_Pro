function report=test_scene_global_salinity()
% Compare to the actual spherical helper without adding its toolbox to path.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
% Byte-identical snapshot of the original toolbox helper. ASCII path also
% works in headless MATLAB sessions with a non-UTF8 filesystem encoding.
source=fullfile(pdir,'tests','private','spherical_salinity_reference_source.txt');
assert(strcmp(p3_file_md5(source),'a18971830c7c7cfb461d3341f0005934'));
file=fullfile(pdir,'data','SSS_global_0.5.mat');
assert(strcmp(p3_file_md5(file),'9ba84c70efddecd93787768bd60d8613'));
q=load(file,'SSS');work=tempname;mkdir(work);addpath(work);guard=onCleanup(@()clean(work)); %#ok<NASGU>
text=fileread(source);text=strrep(text,'function  salinity = salinity_calc(', ...
    'function  salinity = spherical_salinity_reference(');
fid=fopen(fullfile(work,'spherical_salinity_reference.m'),'w');assert(fid>=0);fprintf(fid,'%s',text);fclose(fid);
lat=[-80 -40 -5;0 15 25;35 50 65;75 80 85];
lon=[-170 -130 -80;-50 0 50;80 120 150;160 170 179];
expected=spherical_salinity_reference(q.SSS,-180,180,-90,90,lon',lat');expected(expected<0)=0;
D=struct('salinity_file',file,'sea_salinity',[]);got=p3_scene_salinity(D,lat,lon);
assert(isequaln(got,expected),'P3:GlobalSalinity','Global SSS differs from original spherical helper');
flat=p3_scene_salinity(D,lat(:),lon(:));assert(isequaln(flat,expected(:)));
assert(p3_scene_salinity(D,95,120)~=p3_scene_salinity(D,95,120)); % Outside latitude remains invalid.
% Original frozen S2 salinity must come from this same global source.
S=load(fullfile(pdir,'data','abcd_inputs.mat'),'Lat','Long','atmos_param');
fv=[250 260 268];li=[30 34 40];ix=sub2ind(size(S.Lat),fv,li);
fresh=p3_scene_salinity(D,double(S.Lat(ix)),double(S.Long(ix)));
old=S.atmos_param{19}(ix);delta=max(abs(fresh(:)-old(:)));
assert(delta<=1e-10,'P3:GlobalSalinity','Frozen S2 salinity delta %.12g PSU exceeds 1e-10',delta);
report=struct('passed',true,'global_md5',p3_file_md5(file),'original_helper_bitwise',true, ...
    'frozen_S2_delta_PSU',delta,'test_points',numel(lat),'vector_points_match',true,'full_scene_started',false);
[~,tag]=fileparts(tempname);out=fullfile(pdir,'results',['global_salinity_' tag '.json']);
fid=fopen(out,'w');assert(fid>=0);fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('GLOBAL_SALINITY_ASSERT_PASS original_helper_bitwise=1 grid_points=12 vector_points_match=1 frozen_S2_delta_PSU=%.12g <=1e-10 source_md5=9ba84c70efddecd93787768bd60d8613 report=%s\n',delta,out);
end

function clean(work)
rmpath(work);rmdir(work,'s');
end
