from pathlib import Path
import shutil,hashlib,json,datetime
P=Path('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro');R=P/'logs/sealand_user_stop_20261123';f=P/'DOTLRT_FY3G_MWRI_Main_SeaLand.m';backup=R/'DOTLRT_FY3G_MWRI_Main_SeaLand.before.m';assert not backup.exists();shutil.copy2(f,backup)
s=f.read_text();old="mode = 'overwrite';";assert s.count(old)==1;s=s.replace(old,"mode = 'continue';",1)
old="""        store_reused=p3_tb_product('reuse',TB_filename,run_identity);"""
new="""        reuse_identity=run_identity;
        % Approved stop/resume migration: only the ten completed pre-edit scenes.
        % Rebuild their identity with the old entrypoint hash; every other input,
        % code asset and run option must still match. Never bypass payload checks.
        resume_file=fullfile(pdir,'logs','sealand_user_stop_20261123','resume_compatibility.json');
        if isfile(TB_filename)&&isfile(resume_file)
            resume=jsondecode(fileread(resume_file));
            previous=find(strcmp({resume.completed.scene},date));
            if ~isempty(previous)&&strcmp(p3_file_md5([mfilename('fullpath') '.m']),resume.current_main_md5)
                old_hashes=asset_hashes;
                old_hashes{strcmp(old_hashes(:,1),[mfilename('fullpath') '.m']),2}=resume.previous_main_md5;
                old_config=run_config;old_config.input_identity=p3_hash_value(old_hashes);
                reuse_identity=p3_hash_value(old_config);
                assert(strcmp(reuse_identity,resume.completed(previous).run_identity), ...
                    'P3:ResumeIdentity','Completed scene inputs/options changed; preserved: %s',date);
            end
        end
        store_reused=p3_tb_product('reuse',TB_filename,reuse_identity);"""
assert s.count(old)==1;s=s.replace(old,new);f.write_text(s)
q=json.loads((R/'inventory.json').read_text());manifest=dict(previous_main_md5=hashlib.md5(backup.read_bytes()).hexdigest(),current_main_md5=hashlib.md5(f.read_bytes()).hexdigest(),completed=q['completed'],next_scene=q['last_started'],created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),mode='continue',uncompleted_scene_restarts_from_channel_1=True)
(R/'resume_compatibility.json').write_text(json.dumps(manifest,indent=2))
# Keep source/data provenance and content evidence for the completed products.
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
(R/'completed_products_before.json').write_text(json.dumps({x['file']:sha(Path(x['file'])) for x in q['completed']},indent=2))
print('RESUME_CONFIGURED completed=10 current_scene='+q['last_started'])
