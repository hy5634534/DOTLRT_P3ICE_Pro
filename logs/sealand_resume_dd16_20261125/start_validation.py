from pathlib import Path
import os,resource,subprocess,json
R=Path(__file__).resolve().parent
assert os.getpriority(os.PRIO_PROCESS,0)==0
soft,hard=resource.getrlimit(resource.RLIMIT_NPROC);resource.setrlimit(resource.RLIMIT_NPROC,(min(max(soft,16384),hard),hard))
env=os.environ.copy()
for k in ['OMP_NUM_THREADS','OMP_THREAD_LIMIT','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:env[k]='1'
env['JAVA_TOOL_OPTIONS']='-XX:ActiveProcessorCount=1';env['NODE_OPTIONS']='--max-old-space-size=8192'
with (R/'validation.log').open('ab',buffering=0) as log:
 p=subprocess.Popen(['/home/public/MATLAB/R2022b/bin/matlab','-singleCompThread','-batch',"run('%s');"%(R/'Validate_SeaLand16.m')],stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,env=env,start_new_session=True,close_fds=True)
(R/'validation_process.json').write_text(json.dumps(dict(pid=p.pid,workers_max=8),indent=2));print(p.pid)
