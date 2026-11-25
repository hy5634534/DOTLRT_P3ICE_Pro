function manifest=build_liquid_joint_mex(approved)
% Compile only after separate explicit approval of the staged source manifest.
assert(nargin==1&&isequal(approved,true),'P3:LiquidBuildApproval','Explicit compilation approval required');
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
plan=jsondecode(fileread(fullfile(pdir,'logs','liquid_joint_native_plan_20261106.json')));
record=fullfile(pdir,'logs','liquid_joint_native_build_20261106.json');
assert(strcmp(plan.project,pdir)&&~isfile(record));
assert(strcmp(sha256(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m')),plan.production_main_sha256));
assert(~isfile(fullfile(pdir,'mex',[plan.name '.' mexext])),'Preserve existing binaries');
names=cellstr(plan.build_names);fields=fieldnames(plan.staged_sha256);
for k=1:numel(names)
    field=matlab.lang.makeValidName(names{k});assert(ismember(field,fields));
    assert(strcmp(sha256(fullfile(plan.directory,names{k})),plan.staged_sha256.(field)),'Staged source changed since review');
end
original=fieldnames(plan.original_sha256);
for k=1:numel(original)
    % MATLAB jsondecode replaces filename punctuation with underscores.
    match=names(strcmp(matlab.lang.makeValidName(names),original{k}));assert(numel(match)==1);
    assert(strcmp(sha256(fullfile(plan.source_directory,match{1})),plan.original_sha256.(original{k})));
end
cwd=pwd;g=onCleanup(@()cd(cwd));cd(plan.directory);
args=[{'-compatibleArrayDims','-outdir',fullfile(pdir,'mex'),'-output',plan.name},reshape(names,1,[])];
mex(args{:});manifest=plan;manifest.compiled=true;manifest.compilation_approved=true;
manifest.mex_sha256=sha256(fullfile(pdir,'mex',[plan.name '.' mexext]));
fid=fopen(record,'w');assert(fid>=0);c=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(manifest));
fprintf('LIQUID_JOINT_MEX_BUILD_PASS new_binary=1 prior_binaries_overwritten=0\n');
end
function h=sha256(file)
fid=fopen(file,'r');assert(fid>=0);c=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,8*1024*1024,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
