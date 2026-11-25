from pathlib import Path
import os,json,argparse,resource
from cpu_policy import select
p=argparse.ArgumentParser();p.add_argument('--pid',type=int,required=True);p.add_argument('--workers',type=int,default=32);a=p.parse_args()
assert (Path('/proc')/str(a.pid)).stat().st_uid==os.getuid()
assert os.getpriority(os.PRIO_PROCESS,a.pid)==0,'Use a fresh normal-priority MATLAB session (nice=0)'
policy=select(a.workers,os.sched_getaffinity(a.pid))
# CentOS Python may omit resource.prlimit; libc operates on this owned MATLAB PID.
import ctypes
class RLimit(ctypes.Structure):_fields_=[('soft',ctypes.c_ulonglong),('hard',ctypes.c_ulonglong)]
libc=ctypes.CDLL(None,use_errno=True);limit=RLimit()
if libc.prlimit64(a.pid,resource.RLIMIT_NPROC,None,ctypes.byref(limit))!=0:raise OSError(ctypes.get_errno(),'Read task limits')
soft,hard=limit.soft,limit.hard;new_limit=RLimit(min(max(soft,16384),hard),hard)
if libc.prlimit64(a.pid,resource.RLIMIT_NPROC,ctypes.byref(new_limit),None)!=0:raise OSError(ctypes.get_errno(),'Set task soft limit')
threads=0
for q in Path('/proc').iterdir():
 try:
  if q.name.isdigit() and q.stat().st_uid==os.getuid():threads+=len(list((q/'task').iterdir()))
 except OSError:pass
assert threads+a.workers*160<min(max(soft,16384),hard),'Insufficient same-user thread budget'
mem=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))
assert mem>max(8,a.workers*2)*1024**2,'Insufficient available memory'
# Existing MATLAB JVM/helper threads also share the same physical-core budget.
for task in (Path('/proc')/str(a.pid)/'task').iterdir():
 try:os.sched_setaffinity(int(task.name),policy['cpus'])
 except ProcessLookupError:pass
policy['all_existing_threads_pinned']=True
for task in (Path('/proc')/str(a.pid)/'task').iterdir():
 try:os.sched_setaffinity(int(task.name),policy['cpus'])
 except ProcessLookupError:pass
print(json.dumps(policy))
