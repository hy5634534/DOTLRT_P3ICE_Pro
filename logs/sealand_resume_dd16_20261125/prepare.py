from pathlib import Path
import shutil,json,hashlib
P=Path('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro');R=P/'logs/sealand_resume_dd16_20261125'
files=['DOTLRT_FY3G_MWRI_Main_SeaLand.m','functions/sealand/p3_sealand_rt_native.m','p3_resource_policy.m','README.md','AGENTS.md']
for name in files:
 d=R/'before'/name;d.parent.mkdir(parents=True,exist_ok=True);assert not d.exists();shutil.copy2(P/name,d)
f=P/files[0];s=f.read_text()
def change(a,b):
 global s
 assert s.count(a)==1,(a[:80],s.count(a));s=s.replace(a,b,1)
change('fast8、8流＋8 µm','fast8、8流＋16 µm')
change('默认光学积分8 µm','默认光学积分16 µm')
change("mex_function='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1'; % 旧参考/共享Mie表身份；34种实际RT由rt_policy选择H34内核", "mex_function='mex_matlab_mrt_P3ICE_TBONLY_DD16_H34_LIQPSD_T1'; % 当前已接受16 µm内核；不传液态PSD扩展，保留SeaLand原指数谱")
change("rt_profile='tb_only_dd8';            % 默认8 µm亮温专用方案；reference=原4 µm方案。", "rt_profile='tb_only_dd16';           % 已接受16 µm光学积分；保留原SeaLand PSD与海陆地表规则。")
change('% Direct execution needs the same pool limits/idle timeout as automated runs.\nresource_config=', '% Direct execution applies normal priority, idle physical cores and single threads.\nrt_resource_defaults(pdir,1+logical(flag_parallel)*(num_workers-1));\nresource_config=')
change("p3_assert_speed123_assets(pdir);\nrt_policy=p3_rt_optimization_policy(pdir,rt_profile,habit_count);", "assert(strcmp(rt_profile,'tb_only_dd16')&&habit_count==34&&strcmp(physics_mode,'MPH')&&~high_reference_online, ...\n    'SeaLand:AcceptedDefault','SeaLand production requires the accepted16 H34 MPH path');\nrt_policy=p3_default16_policy(pdir);mex_function=rt_policy.kernel;")
change("p3_assert_all_channel_assets(pdir,high_reference_online);\nspeed_policy=p3_speed123_policy();\nlow_mex='mex_matlab_mrt_spherical_HG_reference';", "speed_policy=p3_speed123_policy();\nlow_mex=rt_policy.kernel;")
# Preserve complete products before any WRF reading/preprocessing; old8 is not relabelled16.
change("    date = scene_list{idx};\n    scene_options=", """    date = scene_list{idx};
    if flag_save==1&&isempty(fov_subset)&&isempty(line_subset)&&isempty(experiment_output_dir)&&~capture_rt_fixture&&isequal(MWRI_frequency_channel,1:26)
        if strcmp(habit_family,'all'),saved_family='G34';else,saved_family=habit_family;end
        saved_file=fullfile(folderPath,date,sprintf('DOTLRT_TB_%s_%s_%s.mat',date,physics_mode,saved_family));
        if isfile(saved_file)
            saved=load(saved_file,'meta_out');
            assert(p3_tb_product('reuse',saved_file,saved.meta_out.run_identity),'SeaLand:SavedProduct','Invalid completed scene');
            fprintf('EXISTING_RESULT_PRESERVED scene=%s optical_dd_um=%g new_RT=0 file=%s\\n', ...
                date,saved.meta_out.run_config.optical_dd_um,saved_file);
            clear saved;continue;
        end
    end
    scene_options=""")
change("fullfile(pdir,'mex',[low_mex '.mexa64']),fullfile(pdir,'mex',[online_mex '.mexa64']), ...", "fullfile(pdir,'mex',[low_mex '.mexa64']), ...")
change("    run_identity=p3_hash_value(run_config);", "    run_config.cloud_psd='original_exponential';run_config.rain_psd='original_exponential';\n    run_config.load_balance='seed42_shuffle_restore_v1';\n    run_identity=p3_hash_value(run_config);")
a=s.index('        reuse_identity=run_identity;');b=s.index("        store_reused=p3_tb_product('reuse',TB_filename,reuse_identity);",a)+len("        store_reused=p3_tb_product('reuse',TB_filename,reuse_identity);")
s=s[:a]+"        store_reused=p3_tb_product('reuse',TB_filename,run_identity);"+s[b:]
change("            ts=tic;\n            batchCalls=", "            stream=RandStream('mt19937ar','Seed',42);schedule=randperm(stream,numel(idx));idx=idx(schedule);\n            ts=tic;\n            batchCalls=")
change("            for ek=1:numel(batchEntries)", "            % Return every row and cache entry to its original record index.\n            [~,restore]=sort(schedule);batchRows=batchRows(restore);batchCalls=batchCalls(restore);batchHits=batchHits(restore);batchEntries=batchEntries(restore);\n            for ek=1:numel(batchEntries)")
f.write_text(s)
f=P/files[1];s=f.read_text();a="""    o=p3_low_hg_rt(orbit,t.zen,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm);
    native_seconds=toc(clock);HV=reshape(o{1},1,2);""";assert s.count(a)==1
s=s.replace(a,"""    % The accepted TB-only kernel retains HG with scf=0 and the original liquid PSD.
    fn=str2func(C.low_mex);
    HV=reshape(fn(orbit,t.zen,1,[C.frs(j) 0 0 200 .05],C.ns,C.nsa,sf,C.nz,t.atm,0),1,2);
    native_seconds=toc(clock);""");f.write_text(s)
f=P/files[2];s=f.read_text().replace('fallback 12 only','fallback 32 only').replace('recommended=12;limit=32;','recommended=32;limit=32;');f.write_text(s)
q=json.loads((P/'logs/sealand_user_stop_20261123/resume_compatibility.json').read_text());(R/'protected_products.json').write_text((P/'logs/sealand_user_stop_20261123/completed_products_before.json').read_text())
(R/'changes.json').write_text(json.dumps(dict(files=files,completed_scenes=len(q['completed']),resume_scene=q['next_scene'],kernel='mex_matlab_mrt_P3ICE_TBONLY_DD16_H34_LIQPSD_T1',optical_dd_um=16,cloud_psd='original_exponential',rain_psd='original_exponential',new_MEX_compilation=False),indent=2))
print('SEALAND16_PREPARED retained_PSD=original_exponential retired_MEX_dependencies_removed=1 shuffle_restore=1')
