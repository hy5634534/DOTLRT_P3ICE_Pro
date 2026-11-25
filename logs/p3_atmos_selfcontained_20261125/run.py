"""Authorized cache-only rebuild; preserves TB products and keeps RT stopped."""
import datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import time

R = Path(__file__).resolve().parent
P = R.parent.parent


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def main():
    lock = (R / 'execution.lock').open('a+')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    state = dict(status='checking_inputs', pid=os.getpid(), RT_calls=0,
                 started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())

    def put():
        temp = R / 'status.partial'
        temp.write_text(json.dumps(state, indent=2))
        temp.replace(R / 'status.json')

    put()
    try:
        assert json.loads((R / 'finite_validation.json').read_text())['passed']
        manifest = json.loads((R / 'manifest.json').read_text())
        assert len(manifest) == 15
        original = {}
        for item in manifest:
            product = Path(item['product'])
            original[str(product)] = sha(product)
            cache = product.parent / ('P3_Atmos_' + item['scene'] + '.mat')
            original[str(cache)] = sha(cache)
        (R / 'original_sha256.json').write_text(json.dumps(original, indent=2))
        soft, hard = resource.getrlimit(resource.RLIMIT_NPROC)
        assert hard >= 16384
        resource.setrlimit(resource.RLIMIT_NPROC, (max(soft, 16384), hard))
        env = os.environ.copy()
        for name in ('OMP_NUM_THREADS', 'OMP_THREAD_LIMIT', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
            env[name] = '1'
        env['JAVA_TOOL_OPTIONS'] = '-XX:ActiveProcessorCount=1'
        env['NODE_OPTIONS'] = '--max-old-space-size=8192'
        command = ['/home/public/anaconda3/bin/python3', '/home/heym/rt_runtime_launcher.py',
                   '--workers', '1', '--', '/home/public/MATLAB/R2022b/bin/matlab',
                   '-singleCompThread', '-batch', "run('%s');" % (R / 'Rebuild_P3_Atmos.m')]
        with (R / 'rebuild.log').open('wb', buffering=0) as log:
            child = subprocess.Popen(command, stdin=subprocess.DEVNULL, stdout=log,
                                     stderr=subprocess.STDOUT, env=env)
            state.update(status='rebuilding', child_pid=child.pid, command=command)
            put()
            while child.poll() is None:
                state['finished_scenes'] = len(list(R.glob('scene_??.json')))
                state['heartbeat_utc'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
                put()
                time.sleep(10)
        state['exit_code'] = child.returncode
        assert child.returncode == 0, 'MATLAB cache rebuild failed; see rebuild.log'
        assert json.loads((R / 'rebuild_validation.json').read_text())['passed']
        for item in manifest:
            product = Path(item['product'])
            assert sha(product) == original[str(product)], 'TB product changed'
            cache = product.parent / ('P3_Atmos_' + item['scene'] + '.mat')
            backup = R / 'before' / item['scene'] / cache.name
            assert sha(backup) == original[str(cache)], 'Cache backup differs'
        state.update(status='complete', TB_SHA256_unchanged=True, backups_SHA256_verified=True,
                     finished_scenes=15, finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        put()
    except Exception as error:
        state.update(status='failed', error=str(error))
        put()
        raise


if __name__ == '__main__':
    main()
