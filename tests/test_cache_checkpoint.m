function test_cache_checkpoint()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
root=tempname;mkdir(root);cleanup=onCleanup(@()rmdir(root,'s'));
key=p3_hash_value(struct('atm',1,'code','v1'));
assert(~strcmp(key,p3_hash_value(struct('atm',2,'code','v1'))));
assert(~strcmp(key,p3_hash_value(struct('atm',1,'code','v2'))));
assert(strcmp(key,p3_hash_value(struct('atm',1,'code','v1'))));
state=p3_checkpoint('open',root,key,'continue');
initial=state.folder;
for i=1:3
    state=p3_checkpoint('append',state,make_row(i,0));
    state=p3_checkpoint('open',root,key,'continue'); % simulate repeated interruption
    assert(state.next==i+1&&size(state.rows,1)==i);
end
files=dir(fullfile(initial,'b_*.mat'));assert(numel(files)==3);
state=p3_checkpoint('append',state,make_row(4,1));
state=p3_checkpoint('open',root,key,'continue');assert(size(state.rows,1)==3&&state.next==5);
state=p3_checkpoint('append',state,make_row(4,0));
state=p3_checkpoint('open',root,key,'continue');assert(size(state.rows,1)==4&&state.next==6);
assert(numel(unique(state.rows(:,1)))==4);
fresh=p3_checkpoint('open',root,key,'overwrite');
assert(~strcmp(fresh.folder,initial)&&isempty(fresh.rows));
assert(numel(dir(fullfile(initial,'b_*.mat')))==5); % previous attempt preserved
other=p3_checkpoint('open',root,p3_hash_value(2),'continue');assert(isempty(other.rows));
% Simulate corrupted identity: continuation must reject it.
bad=fullfile(other.folder,'b_00000001.mat');
p3_save_atomic(bad,struct('block',{make_row(1,0)},'identity','wrong', ...
    'payload_hash',p3_hash_value(make_row(1,0))));
rejected=false;try,p3_checkpoint('open',root,p3_hash_value(2),'continue');catch ME,rejected=strcmp(ME.identifier,'P3:CheckpointMismatch');end
assert(rejected);
corrupt_key=p3_hash_value('corrupt');badstate=p3_checkpoint('open',root,corrupt_key,'continue');
p3_save_atomic(fullfile(badstate.folder,'b_00000001.mat'), ...
    struct('block',{make_row(1,0)},'identity',corrupt_key,'payload_hash','wrong'));
rejected=false;try,p3_checkpoint('open',root,corrupt_key,'continue');catch ME,rejected=strcmp(ME.identifier,'P3:CheckpointCorrupt');end
assert(rejected);
% Final post-refinement table must generate exactly the IDs frozen for RT.
P=struct('np',1,'fv',268,'li',34,'seg4ids',9*ones(60,1));
S=table([268;268],[34;34],[1;2],[6;NaN],[0;2], ...
    'VariableNames',{'fov','line','level','choice_habit','flag_fallback'});
P=p3_finalize_selection(P,S);
assert(P.seg4ids(2)==6&&P.seg4ids(3)==0&&nnz(P.seg4ids)==1&&isequaln(P.SEL,S));
fname=fullfile(root,['quote' char(39) ' space $literal.txt']);
fid=fopen(fname,'w');fwrite(fid,'abc');fclose(fid);
assert(strcmp(p3_file_md5(fname),'900150983cd24fb0d6963f7d28e17f72'));
fprintf('CACHE_CHECKPOINT_PASS: content invalidation, repeated resume, retries, immutable attempts, final selection\n');
end
function row=make_row(i,failed)
row=repmat({0},1,24);row{1}=sprintf('23|%d|1',i);row{24}=failed;
end
