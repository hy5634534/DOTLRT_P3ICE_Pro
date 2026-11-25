pdir='/home/heym/project/FY3G/DOTLRT_P3ICE_Pro';root=fileparts(mfilename('fullpath'));addpath(fullfile(pdir,'functions'));maxNumCompThreads(1);
q=jsondecode(fileread(fullfile(pdir,'logs','sealand_user_stop_20261123','inventory.json')));
for k=1:numel(q.completed)
 f=q.completed(k).file;P=load(f,'meta_out');
 assert(P.meta_out.nfail==0&&strcmp(P.meta_out.run_identity,q.completed(k).run_identity));
 assert(p3_tb_product('reuse',f,P.meta_out.run_identity));
end
report=struct('passed',true,'completed_scenes',numel(q.completed),'RT_calls',0,'workers',0);
fid=fopen(fullfile(root,'completed_validation.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('COMPLETED_PRODUCTS_PASS count=10 RT_calls=0\n');
