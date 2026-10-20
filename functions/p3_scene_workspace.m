function W=p3_scene_workspace(action,project,scene,physics,identity)
% Only newly owned per-run caches. Caller holds the scene/physics store lock.
project=canonical(project);safe(scene);safe(physics);
assert(~isempty(regexp(identity,'^[0-9a-f]{32}$','once')),'P3:WorkspaceIdentity','Invalid workspace identity');
root=fullfile(project,'data','scene_work',scene,physics,identity);inside(project,root);
W=struct('root',root,'prep',fullfile(root,'prep'),'atmosphere',fullfile(root,'atmosphere'), ...
    'brightness',fullfile(root,'tb_cache'),'checkpoints',fullfile(root,'checkpoints'));
owner=fullfile(root,'.p3_scene_workspace.json');
expected=struct('schema',1,'project',project,'scene',scene,'physics',physics,'identity',identity);
switch action
    case 'location'
        return;
    case 'open'
        if ~isfolder(root),mkdir(root);end
        if isfile(owner)
            assert(isequaln(jsondecode(fileread(owner)),expected),'P3:WorkspaceOwner','Workspace ownership mismatch');
        else
            entries=dir(root);assert(numel(entries)==2,'P3:WorkspaceOwner','Do not adopt an unmarked workspace');
            fid=fopen(owner,'w');assert(fid>=0,'P3:WorkspaceWrite','Cannot write workspace owner');
            g=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(expected));clear g;
        end
        for name={'prep','atmosphere','brightness','checkpoints'}
            folder=W.(name{1});inside(root,folder);if ~isfolder(folder),mkdir(folder);end
        end
    case 'clean'
        if ~isfolder(root),return;end
        assert(isfile(owner),'P3:WorkspaceOwner','Only marked new workspaces may be removed');
        assert(isequaln(jsondecode(fileread(owner)),expected),'P3:WorkspaceOwner','Workspace ownership mismatch');
        assert(~isfile(fullfile(root,'PIN')),'P3:WorkspacePinned','Workspace is pinned');
        validate(root,root,true); % Validate the entire tree before deleting anything.
        rmdir(root,'s');
    otherwise
        error('P3:WorkspaceAction','Unknown workspace action');
end
end

function validate(root,folder,first)
% Every entry is checked for symlinks (lstat, no path resolution) and an
% allowed relative name; each path component is lstat'd once when first entered.
if first,assert(~is_symlink(root),'P3:WorkspacePath','Refuse symlink workspace root: %s',root);end
entries=dir(folder);entries=entries(~ismember({entries.name},{'.','..'}));
for k=1:numel(entries)
    p=fullfile(folder,entries(k).name);
    assert(~is_symlink(p),'P3:WorkspacePath','Refuse symlink workspace path: %s',p);
    assert(startsWith(p,[root filesep]),'P3:WorkspacePath','Refuse external workspace path: %s',p);
    rel=strrep(p(numel(root)+2:end),filesep,'/');
    if entries(k).isdir
        allowed={'^prep$','^atmosphere$','^tb_cache$','^tb_cache/[a-f0-9]{2}$', ...
            '^checkpoints$','^checkpoints/[a-f0-9]{32}$','^checkpoints/[a-f0-9]{32}/attempt_[A-Za-z0-9_]+$'};
        assert(matches_any(rel,allowed),'P3:WorkspaceContents','Unexpected workspace directory: %s',rel);
        validate(root,p,false);
    else
        allowed={'^\.p3_scene_workspace\.json$', ...
            '^prep/p3_main_mph_prep_g[12]_[a-f0-9]{32}\.mat$', ...
            '^atmosphere/[a-f0-9]{32}\.(mat|mat\.md5|lock)$', ...
            '^tb_cache/[a-f0-9]{2}/[a-f0-9]{32}\.mat$', ...
            '^checkpoints/\.p3_scene_owner\.json$', ...
            '^checkpoints/[a-f0-9]{32}/attempt_[A-Za-z0-9_]+/b_[0-9]{8}\.mat$'};
        assert(matches_any(rel,allowed),'P3:WorkspaceContents','Unexpected workspace file: %s',rel);
    end
end
end
function yes=is_symlink(p)
yes=logical(java.nio.file.Files.isSymbolicLink(java.io.File(p).toPath()));
end
function yes=matches_any(s,patterns)
yes=any(cellfun(@(p)~isempty(regexp(s,p,'once')),patterns));
end
function inside(root,p)
assert(strcmp(char(java.io.File(p).getAbsolutePath()),canonical(p))&&startsWith(canonical(p),[canonical(root) filesep]), ...
    'P3:WorkspacePath','Refuse external or symlink workspace path: %s',p);
end
function p=canonical(p),p=char(java.io.File(p).getCanonicalPath());end
function safe(s),assert(ischar(s)&&~isempty(regexp(s,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')),'P3:WorkspacePath','Unsafe workspace name');end
