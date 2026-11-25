#!/usr/bin/env python3
"""SeaLand 32-worker full-batch launcher.

Follows the ISMAR 100k production launcher pattern (AGENTS.md §7):
  - pin to 33 physical cores (one logical CPU each), skipping cores 0-31
    (occupied by the running ISMAR pool);
  - OMP/MKL/OPENBLAS threads = 1, JAVA_TOOL_OPTIONS -XX:ActiveProcessorCount=1;
  - record PID/command/env/RLIMIT_NPROC/exit-code/status to a self-contained dir.
"""
import datetime
import json
import os
import pathlib
import resource
import subprocess

P = '/home/heym/project/FY3G/DOTLRT_P3ICE_Pro'
HERE = pathlib.Path(__file__).resolve().parent
LOG = HERE / 'matlab.log'
STATUS = HERE / 'status.json'

# 1) one logical CPU per physical core, skip the first 32 cores (ISMAR pool).
cores = {}
for cpu in sorted(os.sched_getaffinity(0)):
    t = pathlib.Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
    cores.setdefault(((t / 'physical_package_id').read_text().strip(),
                      (t / 'core_id').read_text().strip()), cpu)
all_cpus = sorted(cores.values())
assert len(all_cpus) >= 65, 'not enough physical cores: %d' % len(all_cpus)
cpus = all_cpus[32:65]          # cores 32..64 -> 33 logical CPUs (client + 32 workers)
os.sched_setaffinity(0, cpus)

# 2) environment.
env = dict(os.environ)
for k in ['OMP_NUM_THREADS', 'OMP_THREAD_LIMIT', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS']:
    env[k] = '1'
env['JAVA_TOOL_OPTIONS'] = (env.get('JAVA_TOOL_OPTIONS', '') + ' -XX:ActiveProcessorCount=1').strip()

soft, hard = resource.getrlimit(resource.RLIMIT_NPROC)

# 3) command.
cmd = ['/home/public/MATLAB/R2022b/bin/matlab', '-singleCompThread', '-batch',
       "cd('%s');DOTLRT_FY3G_MWRI_Main_SeaLand" % P]

state = {
    'status': 'running',
    'launcher_pid': os.getpid(),
    'matlab_pid': None,
    'workers': 32,
    'command': cmd,
    'physical_cpus': cpus,
    'RLIMIT_NPROC_soft': soft,
    'RLIMIT_NPROC_hard': hard,
    'JAVA_TOOL_OPTIONS': env['JAVA_TOOL_OPTIONS'],
    'OMP_NUM_THREADS': env['OMP_NUM_THREADS'],
    'matlab_log': str(LOG),
    'status_file': str(STATUS),
    'started_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
}


def write(extra=None):
    if extra:
        state.update(extra)
    (HERE / 'status.tmp').write_text(json.dumps(state, indent=2) + '\n')
    (HERE / 'status.tmp').replace(STATUS)


with open(LOG, 'w') as out:
    proc = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=out,
                            stderr=subprocess.STDOUT, env=env)
    state['matlab_pid'] = proc.pid
    write()
    code = proc.wait()

write({'status': 'finished', 'exit_code': code,
       'finished_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()})
print(json.dumps(state, indent=2))
