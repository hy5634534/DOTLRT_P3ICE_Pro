"""Materialize the independent SeaLand entry; never rewrite the frozen entry."""
from pathlib import Path

root = Path(__file__).resolve().parents[2]
source = root / 'DOTLRT_FY3G_MWRI_Main_Ver8.m'
text = source.read_text()


def replace(old, new, count=1):
    global text
    assert text.count(old) == count, (old[:80], text.count(old), count)
    text = text.replace(old, new)


replace('clc; clearvars', '% Independent SeaLand v1: inherited ocean/RT/PSD logic; new surface adapters only.\nclc; clearvars')
replace("%% 用户配置", "addpath(fullfile(pdir,'functions','sealand'),'-begin');\n%% 用户配置")
replace("scene_input_mode = 'auto';", "scene_input_mode = 'generic';")
replace('num_workers = 32;', 'num_workers = 12;')
replace('native_diag_memory=true; % Small native diagnostic files only; no Mie tables in tmpfs.',
        'native_diag_memory=false; % SeaLand native diagnostics remain inside this Pro workspace.')
replace('num_workers = 12;                           % [MPH新增·性能] parpool worker 数 (本机 144 核/503G; 基准: 12w 最快且与串行逐位一致; 推荐 12、上限 32)',
        'num_workers = 12;                           % SeaLand首版最多12 workers；本轮回归使用串行。')
replace("run_label='speed123_v1';", "run_label='sealand_v1';\ntelsem_root=fullfile(pdir,'data','telsem2_v1');\nallow_telsem_angle_extrapolation=true; % User confirmed official 70/80-degree extension, 2026-11-03.")
replace("'rt_profile','rt_num_streams','capture_rt_fixture','habit_count','habit_family','experiment_output_dir'};", "'rt_profile','rt_num_streams','capture_rt_fixture','habit_count','habit_family','experiment_output_dir', ...\n    'telsem_root','allow_telsem_angle_extrapolation'};")
replace('% G34沿用原all身份与输出名；', "assert(strcmp(scene_input_mode,'generic'),'SeaLand:InputMode','SeaLand requires generic scene inputs');\nassert(num_workers<=12,'SeaLand:WorkerLimit','This release is validated for at most 12 workers');\n% G34沿用原all身份与输出名；")
replace("D=p3_scene_descriptor(pdir,dataset,date,scene_options);", "D=p3_scene_descriptor(pdir,dataset,date,scene_options);\n    W=p3_sealand_wrf(D.wrf);surface_fields=cell(1,2);\n    surface_identity=p3_sealand_telsem('identity',telsem_root);")
replace("'vertical_levels',60,'surface','ocean'", "'vertical_levels',60,'surface','sea_land'")
replace('scene_obs=p3_scene_observation(MWRI_filename,rng);','scene_obs=p3_sealand_observation(MWRI_filename,rng);')
replace('    assets=sort(unique(assets));asset_hashes=cell(numel(assets),2);', '''    extra=dir(fullfile(pdir,'functions','sealand','*.m'));
    for k=1:numel(extra),assets{end+1}=fullfile(extra(k).folder,extra(k).name);end
    assets=[assets {fullfile(telsem_root,'manifest.json'),fullfile(telsem_root,'telsem_batch_v1'), ...
        fullfile(telsem_root,'correlations'),fullfile(telsem_root,'telsem2','mod_mwatlas_m2.F90')}];
    dv=datevec(vertcat(scene_times{:}));
    for mm=unique(dv(:,2))',assets{end+1}=fullfile(telsem_root,sprintf('ssmi_mean_emis_climato_%02d_cov_interpol_M2',mm));end
    assets=sort(unique(assets));asset_hashes=cell(numel(assets),2);''')
replace("'storage_layout','single_mat_memory_v1', ...", "'surface',surface_identity,'allow_telsem_angle_extrapolation',logical(allow_telsem_angle_extrapolation), ...\n        'storage_layout','single_mat_memory_v1', ...")
replace("    TB_filename=fullfile(output_dir,sprintf('DOTLRT_TB_%s_%s%s_F1065.mat',date,physics_mode,result_suffix));", "    if isempty(experiment_output_dir),output_dir=fullfile(pdir,'results','sealand',date,run_identity);end\n    TB_filename=fullfile(output_dir,sprintf('DOTLRT_TB_%s_%s_SeaLand%s_F1065.mat',date,physics_mode,result_suffix));")
replace("        [S,scene_input_cache]=p3_scene_atmosphere(pdir,D,Lat_MWRI_sound,Long_MWRI_sound,px2,dataset,'');", """        px2=unique(px2,'rows');
        [S,Q2]=p3_sealand_scene(D,W,Lat_MWRI_sound,Long_MWRI_sound,px2,dataset);
        surface_fields{2}=p3_sealand_prepare(Q2,Lat_MWRI_sound,Long_MWRI_sound,scene_times{2},px2, ...
            unique([CH([CH.grp]==2).freqs]),telsem_root,allow_telsem_angle_extrapolation);""")
replace('    domain2=inpolygon(targetLon,Lat_MWRI_sound,edgeLon,edgeLat);', '''    domain2=inpolygon(targetLon,Lat_MWRI_sound,edgeLon,edgeLat);
    if any([CH.grp]==2)
        surface_good=false(nfov,nline);ii=sub2ind([nfov nline],px2(:,1),px2(:,2));
        surface_good(ii)=surface_fields{2}.Q.valid;domain2=domain2&surface_good;
    end''')
old="""        if legacy_scene
            A1=p3_wrf_to_pixels(WRFfile, Lat_MWRI_imag(i2v), Long_MWRI_imag(i2v), txtdir);
        else
            A1=p3_scene_wrf_pixels(D,Lat_MWRI_imag(i2v),Long_MWRI_imag(i2v));
            source_meta.thermodynamic_source=A1.thermodynamic_source;
        end"""
replace(old,"""        [A1,ai1,Q1]=p3_sealand_inputs(D,W,Lat_MWRI_imag(i2v),Long_MWRI_imag(i2v),dataset);
        source_meta.thermodynamic_source=A1.thermodynamic_source;
        surface_fields{1}=p3_sealand_prepare(Q1,Lat_MWRI_imag,Long_MWRI_imag,scene_times{1},px1, ...
            unique([CH([CH.grp]==1).freqs]),telsem_root,allow_telsem_angle_extrapolation);""")
replace('for cc=[1 2 4 5 6 7 8 9 10 11 12 13 14 22]', 'for cc=[1 2 4 5 6 7 8 9 10 11 14 22]')
replace('valid1=~A1.outside & ~nn1;', 'valid1=~A1.outside & ~nn1 & surface_fields{1}.Q.valid;')
replace('            % ---- 并行/串行 prep ----', '''            % ---- 并行/串行 prep ----
            for i=1:np
                taskIn{i}.surface=p3_sealand_pixel(surface_fields{grp},fv(i),li(i),CH(ci).freqs);
            end''')
replace('all(isfinite([t.tsk t.u10 t.v10 t.sss])) && all(isfinite(reshape(p3inA(i,:,:),[],1)))',
        'isfinite(t.tsk) && (t.surface.type==2 || all(isfinite([t.u10 t.v10 t.sss]))) && all(isfinite(reshape(p3inA(i,:,:),[],1)))')
replace("        ai1=DOTLRT_atmosphere_inputs(date,slc,A1.ap{2},A1.ap{4},A1.ap{5}, ...\n            A1.ap{6},A1.ap{7},A1.ap{9},A1.ap{10},A1.ap{22},A1.ap{8},A1.ap{11},A1.ap{1},A1.ap{14},dataset,0);", '        % ai1 already uses the verified land AGL surface boundary.')
replace("    TbMap_sb=struct(); valid_mask=zeros(nfov,nline,26);", "    invalid_reason=repmat(uint16(512),nfov,nline,26);\n    TbMap_sb=struct(); valid_mask=zeros(nfov,nline,26);")
replace("                'lat',latv,'lon',lonv,'line',start_line+li(i)-1,'atm',atm,'tsk',tskv,'u10',u10v,'v10',v10v,'sss',sssv);", """                'lat',latv,'lon',lonv,'line',start_line+li(i)-1,'atm',atm,'tsk',tskv,'u10',u10v,'v10',v10v,'sss',sssv);
            taskIn{i}.surface=p3_sealand_pixel(surface_fields{grp},fv(i),li(i),CH(ci).freqs);
            taskIn{i}.ok=taskIn{i}.ok&&taskIn{i}.surface.valid;
            if ~taskIn{i}.surface.valid,taskIn{i}.reason=strjoin({taskIn{i}.reason,taskIn{i}.surface.reason},'+');end
            invalid_reason(fv(i),li(i),ch)=p3_sealand_reason(taskIn{i});""")
replace("        cr=rows([rows{:,2}]==ch & [rows{:,24}]==0,:);", """        failed=rows([rows{:,24}]~=0,:);
        for k=1:size(failed,1),invalid_reason(failed{k,4},failed{k,5},ch)=bitor(invalid_reason(failed{k,4},failed{k,5},ch),uint16(128));end
        cr=rows([rows{:,2}]==ch & [rows{:,24}]==0,:);""")
replace("        valid_mask(:,:,ch)=vm; beam_meta.(sprintf('ch%d',ch))=bm;", """        valid_mask(:,:,ch)=vm; beam_meta.(sprintf('ch%d',ch))=bm;
        rr=invalid_reason(:,:,ch);lost=valid_mask_raw(:,:,ch)&~vm;rr(lost)=bitor(rr(lost),uint16(256));invalid_reason(:,:,ch)=rr;""")
replace("        meta_out=p3_tb_product('write',TB_filename,product,mode);", """        product=p3_sealand_product(product,surface_fields,invalid_reason,surface_identity);
        meta_out=p3_tb_product('write',TB_filename,product,mode);""")
replace("    assert(all(isfinite([t.tsk t.u10 t.v10 t.sss t.zen])),'P3:InvalidSurface','Nonfinite surface/angle');", """    if t.surface.type==1,required=[t.tsk t.u10 t.v10 t.sss t.zen];else,required=[t.tsk t.zen];end
    assert(all(isfinite(required)),'P3:InvalidSurface','Nonfinite required surface/angle');""")
replace('[tbv,native_calls,cache_hits,entries]=p3_cached_brightness(', '[tbv,native_calls,cache_hits,entries]=p3_sealand_cached_brightness(')
replace("assert(ismember(mode,{'continue','overwrite'}),'P3:InvalidMode','Invalid run mode');",
        "assert(strcmp(mode,'continue'),'SeaLand:PreserveProduct','SeaLand preserves existing products; choose a new run label or destination');")
replace('2026-11-03.               % 运行标签；续算时保持不变', '2026-11-03.')
# Generic scenes do not execute inherited sentinel blocks; retain them as audited legacy references.
out = root/'DOTLRT_FY3G_MWRI_Main_SeaLand.m'
assert not out.exists(), 'Preserve an existing SeaLand entry'
out.write_text(text)
print('SEALAND_ENTRY_CREATED; frozen original unchanged')
