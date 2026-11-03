function R=run_sealand_entry(entry,p3_run_override)
% The inherited script clears its workspace; return only final values afterwards.
run(entry);
R=struct('file',TB_filename,'raw',TbMap_raw,'valid',valid_mask_raw,'meta',meta_out);
if exist('captured_rt_fixture','var'),R.fixtures=captured_rt_fixture;end
end
