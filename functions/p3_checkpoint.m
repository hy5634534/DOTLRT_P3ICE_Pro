function state=p3_checkpoint(action,varargin)
% Immutable blocks per attempt. Continue retries failed rows; overwrite starts
% a separate attempt, preserving every prior block and incomplete attempt.
switch action
    case 'open'
        root=varargin{1};key=varargin{2};mode=varargin{3};
        assert(ismember(mode,{'continue','overwrite'}),'P3:InvalidMode','Invalid mode');
        base=fullfile(root,key);if ~isfolder(base),mkdir(base);end
        attempts=dir(fullfile(base,'attempt_*'));attempts=attempts([attempts.isdir]);
        if strcmp(mode,'continue')&&~isempty(attempts)
            [~,ix]=sort({attempts.name});folder=fullfile(base,attempts(ix(end)).name);
        else
            [~,tag]=fileparts(tempname(base));
            folder=fullfile(base,['attempt_' datestr(now,'yyyymmddTHHMMSSFFF') '_' tag]);mkdir(folder);
        end
        state=struct('folder',folder,'key',key,'next',1,'rows',{cell(0,24)},'reused',0);
        files=dir(fullfile(folder,'b_*.mat'));[~,ix]=sort({files.name});files=files(ix);
        seen=containers.Map('KeyType','char','ValueType','logical');
        for i=1:numel(files)
            S=load(fullfile(folder,files(i).name),'block','identity','payload_hash');
            assert(strcmp(S.identity,key),'P3:CheckpointMismatch','Block identity mismatch');
            assert(strcmp(S.payload_hash,p3_hash_value(S.block)),'P3:CheckpointCorrupt','Block payload checksum mismatch');
            assert(size(S.block,2)==24,'P3:InvalidBlock','Invalid block schema');
            seq=sscanf(files(i).name,'b_%d.mat');state.next=max(state.next,seq+1);
            for j=1:size(S.block,1)
                if S.block{j,24}~=0,continue;end % failed RT is pending on continue
                k=S.block{j,1};assert(~isKey(seen,k),'P3:DuplicateBlockRow','Duplicate completed key: %s',k);
                seen(k)=true;state.rows(end+1,:)=S.block(j,:); %#ok<AGROW>
            end
        end
        state.reused=size(state.rows,1);
    case 'append'
        state=varargin{1};block=varargin{2};identity=state.key;
        assert(size(block,2)==24,'P3:InvalidBlock','Invalid block schema');
        filename=fullfile(state.folder,sprintf('b_%08d.mat',state.next));
        assert(~isfile(filename),'P3:BlockExists','Refusing to overwrite block %s',filename);
        p3_save_atomic(filename,struct('block',{block},'identity',identity,'payload_hash',p3_hash_value(block)));
        state.next=state.next+1;
    otherwise
        error('P3:CheckpointAction','Unknown checkpoint action');
end
end
