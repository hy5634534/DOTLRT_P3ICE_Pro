function test_habit_mode_config
% Check the actual main-script configuration without starting RT or a pool.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'));
source=fileread(fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m'));
first=strfind(source,'physics_mode=');last=strfind(source,'% Direct execution needs');
config=source(first(1):last(1)-1);
arts=[1 29 33 8 28 22 18 20 21 2 3 4 5 6 7 9 10 11 12 13 14 15 16 17 19 23 24 26 27 30 31 32 34 36];
family=read_config(config,struct());assert(strcmp(family,'G16'));
modes={'G9','G16','G27','G34'};counts=[9 16 27 34];
for k=1:4
    family=read_config(config,struct('habit_family',modes{k}));
    ids=p3_habit_family_ids(arts,family);
    assert(numel(ids)==counts(k)&&isequal(ids(1:9),1:9));
    if k==2,assert(isequal(ids,[1:9 24 25 26 28 30 32 33]));end
end
assert(strcmp(read_config(config,struct('habit_family','G34')),'all'));
assert(strcmp(read_config(config,struct('habit_count',9)),'all'));
assert(strcmp(read_config(config,struct('physics_mode','S3')),'all'));
failed=false;
try,read_config(config,struct('habit_family','G35'));
catch ME,assert(strcmp(ME.identifier,'P3:HabitFamily'));failed=true;end
assert(failed);
fprintf('HABIT_MODE_CONFIG_ASSERT_PASS default=G16 counts=9,16,27,34 legacy_compatible=1 invalid_rejected=1\n');
end

function family=read_config(config,p3_run_override)
eval(config);
family=habit_family;
end
