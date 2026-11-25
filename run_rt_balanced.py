from pathlib import Path
import os,resource,json
from cpu_policy import select
R=Path(__file__).resolve().parent
policy=select(32);os.sched_setaffinity(0,policy['cpus'])
soft,hard=resource.getrlimit(resource.RLIMIT_NPROC);resource.setrlimit(resource.RLIMIT_NPROC,(min(max(soft,16384),hard),hard))
for key in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[key]='1'
j=os.environ.get('JAVA_TOOL_OPTIONS','')
if '-XX:ActiveProcessorCount=' not in j:os.environ['JAVA_TOOL_OPTIONS']=(j+' -XX:ActiveProcessorCount=1').strip()
print(json.dumps(policy),flush=True)
script=R/'DOTLRT_FY3G_MWRI_Main_Ver8.m'
expression="run('"+str(script).replace("'","''")+"');"
os.execv('/home/public/MATLAB/R2022b/bin/matlab',['matlab','-singleCompThread','-batch',expression])
