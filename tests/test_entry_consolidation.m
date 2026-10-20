function test_entry_consolidation()
% Bounded migration checks: retired source integrity, baseline and guard paths.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'));
names={'DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH.m', ...
    'DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH_fast.m', ...
    'DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m'};
for k=1:numel(names)
    original=p3_test_scene('archive_file',names{k});
    generated=p3_test_scene('render_file',names{k});
    expected=strrep(fileread(original),'pdir=fileparts(mfilename(''fullpath''));', ...
        ['pdir=''' strrep(pdir,'''','''''') ''';']);
    assert(strcmp(fileread(generated),expected));
end
run_baseline_check();
test_fast_public_guards();
test_all_channel_public_guards();
test_speed123_public_guards();
test_rt_batch_assembly();
fprintf('ENTRY_CONSOLIDATION_ASSERT_PASS archived_rendering_exact=3 baseline=1 guard_groups=3 batch_assembly=1 whole_scene_started=0\n');
end
