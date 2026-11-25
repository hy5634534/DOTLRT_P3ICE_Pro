function manifest=build_seg4_optical_mex(approved)
% No compilation without separate approval; preserve production binaries.
assert(nargin==1 && isequal(approved,true),'P3:OpticalBuildApproval','Explicit compilation approval required');
pdir=fileparts(fileparts(mfilename('fullpath')));
plan=jsondecode(fileread(fullfile(pdir,'logs','seg4_optical_native_plan_20261114.json')));
record=fullfile(pdir,'logs','seg4_optical_native_build_20261114.json');
assert(strcmp(plan.project,pdir) && ~isfile(record));
assert(startsWith(plan.directory,[fullfile(pdir,'scratch') filesep]));
target=fullfile(pdir,'mex',[plan.name '.' mexext]);assert(~isfile(target),'Preserve existing binary');
assert(strcmp(sha256(fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64')), ...
    plan.production_mex_sha256),'Production kernel changed');
names=cellstr(plan.build_names);
for i=1:numel(names)
    key=matlab.lang.makeValidName(names{i});
    assert(strcmp(sha256(fullfile(plan.directory,names{i})),plan.staged_sha256.(key)),'Reviewed diagnostic source changed');
end
keys=fieldnames(plan.original_sha256);
for i=1:numel(keys)
    % Only five known input source files; JSON punctuation is normalized by MATLAB.
    originals={'variables.f90','softmie_lut_disk_v1.f90','bhmie.f', ...
        'hydrometeor_P3_psd_gridcache_dd4.f90','hydro_master_derivatives.f90'};
    match=originals(strcmp(matlab.lang.makeValidName(originals),keys{i}));assert(isscalar(match));
    assert(strcmp(sha256(fullfile(plan.source_directory,match{1})),plan.original_sha256.(keys{i})));
end
cwd=pwd;guard=onCleanup(@()cd(cwd));cd(plan.directory);
mex('-compatibleArrayDims','-outdir',fullfile(pdir,'mex'),'-output',plan.name,names{:});
manifest=plan;manifest.compiled=true;manifest.mex_sha256=sha256(target);
fid=fopen(record,'w');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(manifest));
fprintf('OPTICAL_MEX_BUILD_PASS new_binary=1 production_overwritten=0 RT_linked=0\n');
end

function h=sha256(file)
fid=fopen(file,'r');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true
    b=fread(fid,8*1024*1024,'*uint8');if isempty(b),break;end
    md.update(typecast(b,'int8'));
end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
