function manifest=build_habit34_mex()
% Invoke only after approval of the four reviewed new-name H34 binaries.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
plan=jsondecode(fileread(fullfile(pdir,'logs','arts34_native_plan_v1.json')));
target=fullfile(pdir,'logs','arts34_native_build_v1.json');
assert(strcmp(plan.project,pdir)&&~isfile(target),'P3:H34BuildExists','Preserve existing native builds');
names=cellstr(plan.build_names);cwd=pwd;guard=onCleanup(@()cd(cwd)); %#ok<NASGU>
for v=1:numel(plan.variants)
    x=plan.variants(v);assert(~isfile(fullfile(pdir,'mex',[x.name '.' mexext])));
    cd(x.directory);
    for j=1:numel(names)
        key=matlab.lang.makeValidName(names{j});
        assert(strcmp(p3_file_md5(names{j}),x.sources.(key)),'P3:H34StageChanged','Review modified staged source');
        assert(strcmp(p3_file_md5(fullfile(pdir,'src',names{j})),plan.original_sources.(key)));
    end
    assert(strcmp(p3_file_md5(fullfile(pdir,'src','hydrometeor_P3_psd_gridcache_dd4_online.f90')),plan.online_source_md5));
    args=[{'-compatibleArrayDims','-outdir',fullfile(pdir,'mex'),'-output',x.name},reshape(names,1,[])];
    mex(args{:});
    plan.variants(v).mex_md5=p3_file_md5(fullfile(pdir,'mex',[x.name '.' mexext]));
end
manifest=plan;manifest.compiled=true;
fid=fopen(target,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(manifest)); %#ok<NASGU>
fprintf('H34_BUILD_ASSERT_PASS variants=4 frozen_sources_unchanged=1 existing_mex_overwritten=0\n');
end
