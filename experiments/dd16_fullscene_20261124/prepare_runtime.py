from pathlib import Path
import os,sys,json,shutil,fcntl
r=Path('/home/heym/ISMAR/forward_performance/fullscene_dd16_comparison_20261124');e=Path('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro/experiments/dd16_fullscene_20261124')
os.sched_setaffinity(0,set(range(8,16)))
for k in ['OMP_NUM_THREADS','OMP_THREAD_LIMIT','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
os.environ['JAVA_TOOL_OPTIONS']='-XX:ActiveProcessorCount=1'
sys.path.insert(0,str(r));import runtime as engine
engine.R=e;engine.STATE={'pid':os.getpid(),'project':'Pro_preparation','default_changed':False}
with (e/'preparation.lock').open('a+') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 jobs=[('Pro_baseline_check',"cd('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro');addpath('tests');run_baseline_check();"),('Pro_build_dd16',"run('%s');"%(e/'build.m'))]
 for name,expression in jobs:
  engine.matlab(name,expression,8)
  for suffix in ['.log','_resource.json']:shutil.copy2(e/'Logs'/(name+suffix),r/'Logs'/(name+suffix))
 engine.status(state='complete',step='baseline_and_build_passed')
print('PRO_PREPARATION_PASS baseline_exit=0 build_exit=0 production_modified=0',flush=True)
