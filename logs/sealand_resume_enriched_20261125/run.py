"""User-authorized 32-worker SeaLand continuation, retaining 15 complete scenes."""
from pathlib import Path
import datetime
import fcntl
import hashlib
import json
import os
import re
import resource
import subprocess
import time

R = Path(__file__).resolve().parent
P = R.parent.parent


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def digest(path, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def main():
    lock = (P / 'logs/sealand_execution.lock').open('a+')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    state = dict(status='preflight', supervisor_pid=os.getpid(), started_utc=now())

    def put():
        temp = R / 'status.partial'
        temp.write_text(json.dumps(state, indent=2))
        temp.replace(R / 'status.json')

    put()
    try:
        prior = P / 'logs/p3_atmos_selfcontained_20261125'
        report = json.loads((prior / 'independent_validation.json').read_text())
        assert report['passed'] and report['scenes'] == 15
        for file, expected in report['source_sha256'].items():
            assert digest(P / file) == expected, 'Verified cache/entry code changed: ' + file
        manifest = json.loads((prior / 'manifest.json').read_text())
        original = json.loads((prior / 'original_sha256.json').read_text())
        protected = {}
        for item in manifest:
            file = item['product']
            assert digest(file) == original[file], 'Completed TB changed: ' + file
            protected[file] = original[file]
        (R / 'protected_products.json').write_text(json.dumps(protected, indent=2))
        entry = P / 'DOTLRT_FY3G_MWRI_Main_SeaLand.m'
        source = entry.read_text()
        assert re.search(r"(?m)^mode\s*=\s*'continue'", source)
        assert re.search(r'(?m)^num_workers\s*=\s*32', source)
        assert re.search(r'(?m)^reuse_complete_result\s*=\s*true', source)
        assert "rt_profile='tb_only_dd16'" in source
        root = P.parent / 'data/snow_sea'
        scenes = sorted(p.name for p in root.iterdir() if p.is_dir() and re.fullmatch(r'\d{8}_\d{4}_\d+to\d+', p.name))
        pending = [s for s in scenes if not (root / s / ('DOTLRT_TB_' + s + '_MPH_G16.mat')).exists()]
        assert pending[0] == '20240114_2059_1400to1580'
        build = json.loads((P / 'runtime_defaults_20261124/build_identity.json').read_text())
        kernel = P / 'mex' / (build['name'] + '.mexa64')
        assert digest(kernel, 'md5') == build['mex_md5'], 'Accepted 16um kernel changed'
        for task in Path('/proc').iterdir():
            try:
                if task.name.isdigit() and task.stat().st_uid == os.getuid():
                    cmd = (task / 'cmdline').read_bytes()
                    assert not (b'glnxa64/MATLAB' in cmd and entry.name.encode() in cmd), 'Duplicate SeaLand RT'
            except (FileNotFoundError, PermissionError):
                pass
        soft, hard = resource.getrlimit(resource.RLIMIT_NPROC)
        assert hard >= 16384
        resource.setrlimit(resource.RLIMIT_NPROC, (max(soft, 16384), hard))
        mem = int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))
        assert mem >= 128 * 1024**2, 'Insufficient memory for 32-worker production'
        env = os.environ.copy()
        for name in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
            env[name] = '1'
        env['JAVA_TOOL_OPTIONS'] = '-XX:ActiveProcessorCount=1'
        env['NODE_OPTIONS'] = '--max-old-space-size=8192'
        command = ['/home/public/anaconda3/bin/python3', '/home/heym/rt_runtime_launcher.py',
                   '--workers', '32', '--', '/home/public/MATLAB/R2022b/bin/matlab',
                   '-singleCompThread', '-batch', "run('%s');" % entry]
        state.update(status='running', workers=32, nice=0, integration_um=16,
                     completed_before=15, total_scenes=len(scenes), remaining_scenes=len(pending),
                     resume_scene=pending[0], command=command, kernel_sha256=digest(kernel),
                     source_sha256=report['source_sha256'], production_started_utc=now())
        with (R / 'matlab.log').open('wb', buffering=0) as log:
            child = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log,
                                     stderr=subprocess.STDOUT, env=env)
            state['child_pid'] = child.pid
            put()
            # Normal priority, selected physical cores and application-level
            # shuffle/restore are enforced by the existing launcher/entry.
            while child.poll() is None:
                lines = (R / 'matlab.log').read_text(errors='replace').splitlines()
                policy = [x for x in lines if x.startswith('RT_RESOURCE_POLICY ')]
                if policy:
                    cpus = json.loads(policy[-1].split('RT_RESOURCE_POLICY ', 1)[1])['cpus']
                    state['physical_cpus'] = cpus
                    os.sched_setaffinity(0, cpus)
                state['heartbeat_utc'] = now()
                put()
                time.sleep(15)
        state.update(status='complete' if child.returncode == 0 else 'failed',
                     exit_code=child.returncode, finished_utc=now())
        put()
    except Exception as error:
        state.update(status='failed', error=str(error), finished_utc=now())
        put()
        raise


if __name__ == '__main__':
    main()
