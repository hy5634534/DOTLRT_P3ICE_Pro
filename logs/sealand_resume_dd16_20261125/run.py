"""Authorized SeaLand continuation: finite checks, preserved8 products, then32-worker16um RT."""
from pathlib import Path
import datetime,fcntl,hashlib,json,os,resource,subprocess,time
R=Path(__file__).resolve().parent;P=R.parent.parent;PY='/home/public/anaconda3/bin/python3';MAT='/home/public/MATLAB/R2022b/bin/matlab'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def put(d):
 q=R/'status.partial';q.write_text(json.dumps(d,indent=2));q.replace(R/'status.json')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def run():
 lock=(P/'logs/sealand_execution.lock').open('a+');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 assert os.getpriority(os.PRIO_PROCESS,0)==0
 soft,hard=resource.getrlimit(resource.RLIMIT_NPROC);assert hard>=16384;resource.setrlimit(resource.RLIMIT_NPROC,(max(soft,16384),hard))
 env=os.environ.copy()
 for k in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):env[k]='1'
 env['JAVA_TOOL_OPTIONS']='-XX:ActiveProcessorCount=1';env['NODE_OPTIONS']='--max-old-space-size=8192'
 state=dict(status='waiting_finite_validation',supervisor_pid=os.getpid(),started_utc=now(),workers=0,production_started=False);put(state)
 try:
  # Wait only on this task's existing8-worker finite validation; never touch other jobs.
  vp=json.loads((R/'validation_process.json').read_text())['pid']
  deadline=time.monotonic()+1800
  while (Path('/proc')/str(vp)).exists():
   st=(Path('/proc')/str(vp)/'stat').read_text().rsplit(')',1)[1].split()[0]
   if st=='Z':break
   if time.monotonic()>deadline:raise RuntimeError('Finite validation exceeded30-minute budget; formal RT not started')
   time.sleep(5)
  q=json.loads((R/'validation.json').read_text());assert q['passed'] and q['workers']==8 and q['nfail']==0
  state.update(status='verifying_completed_products',stage='history_check');put(state)
  cmd=[PY,'/home/heym/rt_runtime_launcher.py','--workers','1','--',MAT,'-singleCompThread','-batch',"run('%s');"%(R/'Check_Completed.m')]
  with (R/'completed_check.log').open('ab',buffering=0) as f:
   p=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,env=env);state['child_pid']=p.pid;put(state);code=p.wait()
  state['history_check_exit_code']=code;put(state);assert code==0,'Historical product validation failed'
  protected=json.loads((R/'protected_products.json').read_text());assert all(sha(Path(p))==h for p,h in protected.items()),'Completed product changed'
  # Record exactly which already-complete products are kept8um; do not relabel them16um.
  (R/'preserved_products_verification.json').write_text(json.dumps(dict(passed=True,count=len(protected),SHA256_unchanged=True,checked_utc=now()),indent=2))
  main=P/'DOTLRT_FY3G_MWRI_Main_SeaLand.m';before=R/'before/DOTLRT_FY3G_MWRI_Main_SeaLand.m'
  (R/'source_identity.json').write_text(json.dumps(dict(main_sha256=sha(main),before_sha256=sha(before),surface_adapter_sha256=sha(P/'functions/sealand/p3_sealand_rt_native.m'),resource_policy_sha256=sha(P/'rt_apply_resources.py'),integration_um=16,workers=32,nice=0,load_balance='seed42_shuffle_restore_v1'),indent=2))
  readme=P/'README.md';text=readme.read_text();marker='## 2. 项目当前状态\n';note='\n- **2026-11-25 SeaLand16 µm续算已授权启动**：入口已接入当前已验收16 µm MEX及nice=0、较空闲32个物理核、单线程数值库和seed42打散/原索引恢复。保留SeaLand云水/雨水原指数谱、G16和FASTEM6/TELSEM2，不切换云水Gamma。前10个已完成8 µm结果经payload与SHA256检查保留，不重算、不改成16 µm标签；从`20240111_1937_300to500`通道1续算。新结果沿用原文件名，metadata如实记录16 µm与内核。有限3像元×26通道、8-worker海陆回归通过；完整整批尚未完成。运行状态/资源/有限验证见`logs/sealand_resume_dd16_20261125/`。\n'
  assert marker in text;readme.write_text(text.replace(marker,marker+note,1))
  agents=P/'AGENTS.md';agents.open('a').write('\n## 2026-11-25 SeaLand入口与续跑默认\nSeaLand也使用已接受16 µm内核、默认32 workers、正常优先级、较空闲32个不同物理核、记录打散后恢复原索引；小测试仍最多8 workers。保留其原云水/雨水指数谱及海陆地表，不因Pro海洋主入口默认Gamma而改变SeaLand PSD。已有完整结果须通过payload检查后原样保留，含历史8 µm结果；新旧步长依metadata区分，不覆盖、不伪装同一数值版本。新增RT入口复用rt_resource_defaults及统一资源策略，所有既有线程与worker受同一32核预算约束。\n')
  # Reject a duplicate SeaLand compute process, preserving unrelated jobs.
  for d in Path('/proc').iterdir():
   try:
    if d.name.isdigit() and d.stat().st_uid==os.getuid():
     command=(d/'cmdline').read_bytes()
     if b'bin/glnxa64/MATLAB' in command and b'DOTLRT_FY3G_MWRI_Main_SeaLand' in command:raise RuntimeError('Another SeaLand MATLAB is already running: '+d.name)
   except (FileNotFoundError,PermissionError):pass
  available=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))
  assert available>=128*1024**2,'Need128GiB available for formal32-worker task'
  command=[PY,'/home/heym/rt_runtime_launcher.py','--workers','32','--',MAT,'-singleCompThread','-batch',"run('%s');"%main]
  state.update(status='running',stage='full_batch_RT',workers=32,nice=0,integration_um=16,production_started=True,production_started_utc=now(),command=command,completed_before=10,resume_scene='20240111_1937_300to500');put(state)
  start=time.monotonic()
  with (R/'matlab.log').open('ab',buffering=0) as out:
   p=subprocess.Popen(command,stdout=out,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,env=env);state['child_pid']=p.pid;put(state)
   while p.poll() is None:
    lines=(R/'matlab.log').read_text(errors='replace').splitlines()
    policies=[x for x in lines if x.startswith('RT_RESOURCE_POLICY ')]
    if policies:
     cpus=json.loads(policies[0].split('RT_RESOURCE_POLICY ',1)[1])['cpus'];state['physical_cpus']=cpus;os.sched_setaffinity(0,cpus)
    state['elapsed_seconds']=time.monotonic()-start;state['heartbeat_utc']=now();put(state);time.sleep(15)
   code=p.returncode
  state.update(status='complete' if code==0 else 'failed',exit_code=code,finished_utc=now());put(state)
 except Exception as e:
  state.update(status='failed',error=str(e),exit_code=1,finished_utc=now());put(state);raise
if __name__=='__main__':run()
