function result=p3_test_scene(kind,config)
% Test-only scene adapter. Daily use directly runs DOTLRT_FY3G_MWRI_Main_Ver8.m.
% Archived originals stay byte-identical; only generated test copies fix pdir.
if nargin<2
    if ischar(kind),result=@(cfg)p3_test_scene(kind,cfg);return;end
    config=kind;kind='auto';
end
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'functions'),fullfile(pdir,'mex'),fullfile(pdir,'functions','vendor'));
if ismember(kind,{'archive_file','render_file'})
    result=archive_file(pdir,config);
    if strcmp(kind,'render_file'),result=render_legacy(pdir,result);end
    return;
end
assert(isstruct(config)&&isscalar(config),'P3:InvalidConfig','Use a scalar configuration struct');
cached='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1';
dd4='mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1';
if strcmp(kind,'auto')
    if isfield(config,'mex_function')&&~ismember(config.mex_function,{cached,dd4})
        kind='fast';
    else,kind='all';end
end
if strcmp(kind,'all')
    if ~isfield(config,'mex_function')||strcmp(config.mex_function,cached)
        kind='speed123';
    else
        assert(strcmp(config.mex_function,dd4),'P3:AllChannelBackend','Use the archived reference for earlier backends');
        kind='legacy_all';
    end
end
switch kind
    case 'speed123'
        if isfield(config,'mex_function')
            assert(strcmp(config.mex_function,cached),'P3:Speed123Backend','Current tests require the cached backend');
        end
        config.mex_function=cached;
        % Regression drivers intentionally test block replay and keep referenced artifacts.
        % Production defaults still reuse verified complete results and manage retention.
        if ~isfield(config,'reuse_complete_result'),config.reuse_complete_result=false;end
        if ~isfield(config,'cleanup_completed_checkpoints'),config.cleanup_completed_checkpoints=false;end
        if ~isfield(config,'pin_result'),config.pin_result=true;end
        script=fullfile(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8.m');
    case 'legacy_all'
        script=render_legacy(pdir,archive_file(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m'));
    case 'fast'
        script=render_legacy(pdir,archive_file(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH_fast.m'));
    case 'frozen'
        script=render_legacy(pdir,archive_file(pdir,'DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH.m'));
    otherwise
        error('P3:TestVariant','Unknown test variant %s',kind);
end
result=execute(script,p3_resource_policy(config));
end

function path=archive_file(pdir,name)
catalog=jsondecode(fileread(fullfile(pdir,'tests','legacy_entrypoints.json')));
ix=find(strcmp({catalog.files.name},name));
assert(isscalar(ix),'P3:LegacyEntryMissing','Unknown archived entry %s',name);
item=catalog.files(ix);path=fullfile(pdir,item.path);
assert(isfile(path)&&strcmp(p3_file_md5(path),item.md5),'P3:LegacyEntryChanged','Archived entry changed: %s',name);
end

function script=render_legacy(pdir,original)
code=fileread(original);needle='pdir=fileparts(mfilename(''fullpath''));';
assert(numel(strfind(code,needle))==1,'P3:LegacyRoot','Expected exactly one original project-root assignment');
replacement=['pdir=''' strrep(pdir,'''','''''') ''';'];
code=strrep(code,needle,replacement);
key=p3_hash_value({p3_file_md5(original),pdir});
folder=fullfile(pdir,'scratch','legacy_entry_tests',key);
if ~isfolder(folder),mkdir(folder);end
[~,name,ext]=fileparts(original);script=fullfile(folder,[name ext]);
if isfile(script)
    assert(strcmp(fileread(script),code),'P3:LegacyTestCopyChanged','Generated legacy test copy changed');
    return;
end
tmp=[tempname(folder) '.m'];fid=fopen(tmp,'w','n','UTF-8');assert(fid>=0);
guard=onCleanup(@()fclose(fid));fprintf(fid,'%s',code);clear guard;
[ok,msg]=movefile(tmp,script);assert(ok,'P3:LegacyTestCopy','%s',msg);
end

function result=execute(script,config)
p3_run_override=config; %#ok<NASGU>
run(script);
result=struct('file',TB_filename,'meta',meta_out);
end
