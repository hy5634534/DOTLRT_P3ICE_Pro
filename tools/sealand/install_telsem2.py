"""Install a supplied official TELSEM2 archive and build a standalone batch tool."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def install(archive):
    project = Path(__file__).resolve().parents[2]
    root = project / 'data' / 'telsem2_v1'
    if root.exists():
        raise RuntimeError('Preserve existing TELSEM2 installation: ' + str(root))
    root.mkdir()
    with tarfile.open(archive, 'r:bz2') as tar:
        for member in tar:
            path = Path(member.name)
            if path.is_absolute() or '..' in path.parts or not (member.isfile() or member.isdir()):
                raise ValueError('Unsafe atlas archive member: ' + member.name)
            dest = root / path
            if member.isdir():
                dest.mkdir(parents=True, exist_ok=True)
            else:
                dest.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as src, dest.open('xb') as out:
                    shutil.copyfileobj(src, out)
    for month in range(1, 13):
        assert (root / ('ssmi_mean_emis_climato_%02d_cov_interpol_M2' % month)).is_file()
    assert (root / 'correlations').is_file()
    build = root / 'build'; build.mkdir()
    source = project / 'tools/sealand/telsem_batch.f90'
    compiler = shutil.which('gfortran')
    assert compiler, 'gfortran unavailable; no model substitution is allowed'
    exe = root / 'telsem_batch_v1'
    command = [compiler, '-O2', '-fcheck=bounds', '-fPIC', '-ffree-line-length-none',
               str(root / 'telsem2/mod_mwatlas_m2.F90'), str(source), '-o', str(exe)]
    subprocess.run(command, cwd=build, check=True)
    # Keep the official sample available for independent scalar/vector validation.
    subprocess.run([compiler, '-O2', '-fcheck=bounds', str(root / 'telsem2/mod_mwatlas_m2.F90'),
                    str(root / 'telsem2/test_telsem2.F90'), '-o', str(root / 'test_telsem2_official')],
                   cwd=build, check=True)
    files = [dict(path=str(p.relative_to(root)), sha256=sha(p)) for p in sorted(root.rglob('*')) if p.is_file()]
    manifest = dict(schema=1, model='TELSEM2', distribution='official NWP SAF standalone atlas',
                    source_url='https://nwp-saf.eumetsat.int/downloads/emis_data/telsem2_mw_atlas.tar.bz2',
                    archive_sha256=sha(archive), files=files, wrapper_source_sha256=sha(source),
                    compiler=subprocess.check_output([compiler, '--version'], text=True).splitlines()[0],
                    build_command=command, native_resolution_deg=0.25,
                    license_notice='Copyright 2016 EUMETSAT, All Rights Reserved. Official notice retained in telsem2/mod_mwatlas_m2.F90; no redistribution permission inferred.',
                    angular_documentation='readme.txt states 0--60 deg; module test_inputs permits 0--90 deg; record any queries above 60 deg explicitly',
                    limitations=['monthly climatology, not instantaneous snow or soil physics',
                                 'native equal-area cells; no nearest-cell fallback',
                                 'single TSK and polarized specular reflection'])
    (root / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('TELSEM2_INSTALL_PASS', len(files), manifest['archive_sha256'])


if __name__ == '__main__':
    install(Path(sys.argv[1]).resolve())
