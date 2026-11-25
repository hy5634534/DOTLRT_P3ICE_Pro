"""RT调度：普通优先级、启动时空闲物理核选择；不修改其他用户进程。"""
import os,time,json,subprocess
from pathlib import Path

def counters():
    result={}
    for line in Path('/proc/stat').read_text().splitlines():
        name,*values=line.split()
        if name.startswith('cpu') and name[3:].isdigit():
            a=list(map(int,values));result[int(name[3:])]=(sum(a[:8]),a[3]+a[4])
    return result

def rank_cores(topology, allowed, before, after, count):
    groups={}
    for cpu in allowed:
        if cpu in before and cpu in after:
            total=after[cpu][0]-before[cpu][0];idle=after[cpu][1]-before[cpu][1]
            busy=max(0.,min(1.,1-idle/total)) if total>0 else 1.
            groups.setdefault(topology[cpu],[]).append((busy,cpu))
    ranked=[]
    for key,siblings in groups.items():
        # Prefer an idle physical core, accounting for all allowed SMT siblings.
        ranked.append((sum(x[0] for x in siblings)/len(siblings),min(siblings)[1],key))
    ranked.sort()
    if len(ranked)<count:raise RuntimeError('Insufficient distinct physical cores: %s < %s'%(len(ranked),count))
    return sorted(x[1] for x in ranked[:count]),[dict(cpu=c,busy_fraction=b,physical_core=list(k)) for b,c,k in ranked]

def select(count,allowed=None,seconds=2.):
    if not 1<=count<=32:raise ValueError('RT core budget must be 1..32')
    if os.getpriority(os.PRIO_PROCESS,0)!=0:raise RuntimeError('Start RT from a normal-priority fresh shell (nice=0); do not inherit nice=10')
    allowed=sorted(os.sched_getaffinity(0) if allowed is None else allowed)
    topology={}
    for c in allowed:
        p=Path('/sys/devices/system/cpu/cpu%d/topology'%c)
        topology[c]=tuple((p/n).read_text().strip() for n in ('physical_package_id','core_id'))
    before=counters();time.sleep(seconds);after=counters()
    cpus,ranking=rank_cores(topology,allowed,before,after,count)
    return dict(policy='normal_idle_physical_cores_v1',nice=0,workers=count,cpus=cpus,sample_seconds=seconds,ranking=ranking,selection_unix=time.time(),selection_scope='At job start; fixed affinity during job; no priority changes to other processes')

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=32);p.add_argument('command',nargs=argparse.REMAINDER);a=p.parse_args()
    command=a.command[1:] if a.command[:1]==['--'] else a.command
    policy=select(a.workers);os.sched_setaffinity(0,policy['cpus'])
    for name in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[name]='1'
    os.environ['JAVA_TOOL_OPTIONS']='-XX:ActiveProcessorCount=1'
    print(json.dumps(policy),flush=True)
    if command:os.execvp(command[0],command)
