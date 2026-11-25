function rt_resource_defaults(pdir,workers)
% Resource-only defaults, before pool creation; never changes another session.
validateattributes(workers,{'numeric'},{'scalar','integer','>=',1,'<=',32});
for key={'OMP_NUM_THREADS','OMP_THREAD_LIMIT','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'},setenv(key{1},'1');end
j=getenv('JAVA_TOOL_OPTIONS');if ~contains(j,'-XX:ActiveProcessorCount='),setenv('JAVA_TOOL_OPTIONS',strtrim([j ' -XX:ActiveProcessorCount=1']));end
maxNumCompThreads(1);
cmd=sprintf('/home/public/anaconda3/bin/python3 "%s" --pid %d --workers %d',fullfile(pdir,'rt_apply_resources.py'),feature('getpid'),workers);
[status,msg]=system(cmd);assert(status==0,'RT:ResourcePolicy','%s',msg);fprintf('RT_RESOURCE_POLICY %s\n',strtrim(msg));
end
