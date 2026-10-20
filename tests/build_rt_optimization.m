function manifest=build_rt_optimization()
% Run only after explicit authorization to compile these new-name candidates.
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
plan=jsondecode(fileread(fullfile(pdir,'logs','rt_optimization_v1_plan.json')));
target=fullfile(pdir,'logs','rt_optimization_v1_build.json');
assert(strcmp(plan.project,pdir)&&~isfile(target),'P3:RTBuildExists','Preserve an existing build');
names=cellstr(plan.build_names);cwd=pwd;guard=onCleanup(@()cd(cwd));
for v=1:numel(plan.variants)
    variant=plan.variants(v);
    assert(~isfile(fullfile(pdir,'mex',[variant.name '.' mexext])),'P3:RTBuildExists','Do not overwrite a MEX');
    cd(variant.directory);
    for j=1:numel(names)
        key=matlab.lang.makeValidName(names{j});
        assert(strcmp(p3_file_md5(names{j}),variant.sources.(key)),'P3:RTStageChanged','Review changed staged source');
        assert(strcmp(p3_file_md5(fullfile(pdir,'src',names{j})),plan.original_sources.(key)));
    end
    args=[{'-compatibleArrayDims','-outdir',fullfile(pdir,'mex'),'-output',variant.name},reshape(names,1,[])];
    mex(args{:});
    plan.variants(v).mex_md5=p3_file_md5(fullfile(pdir,'mex',[variant.name '.' mexext]));
end
manifest=plan;manifest.compiled=true;
fid=fopen(target,'w');assert(fid>=0);g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(manifest));
fprintf('RT_CANDIDATE_BUILD_ASSERT_PASS variants=%d existing_mex_overwritten=0\n',numel(plan.variants));
end
