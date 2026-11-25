"""Serial full-scene supervisor. Only the two approved products are published."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from datetime import datetime, timezone
import numpy as np
import h5py
from compare_liquid_scene import compare, load

P=Path(__file__).resolve().parents[1]
SCENE='20240113_1844_1150to1250'
PUBLIC=P.parent/'data/snow_sea'/SCENE


def sha(file):
    h=hashlib.sha256()
    with Path(file).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def verify_choices(reference, candidate):
    def groups(file):
        result={}
        with h5py.File(file,'r') as f:
            g=f['freeze/choice_groups'];count=g['group'].size
            for i in range(count):
                def value(key):return f[g[key][()].ravel()[i]][()]
                group=int(value('group').ravel()[0]);path=''.join(chr(int(x)) for x in value('path').ravel())
                result[group,path]={k:value(k) for k in ['fov','line','valid','seg4ids']}
        return result
    a,b=groups(reference),groups(candidate);assert a.keys()==b.keys()
    for key in a:
        for name in a[key]:assert np.array_equal(a[key][name],b[key][name]),(key,name,'ice selection changed')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    root=args.output.resolve();assert root.parent==P/'results';root.mkdir(exist_ok=False)
    state=dict(status='starting',scene=SCENE,max_workers=32,pid=os.getpid(),stage='audit',products={},published={},
               full_scene_authorization='User authorized separate rain/cloud full-scene runs and exact publication paths',
               default_changed=False,joint_test=False)
    def status(stage,**extra):
        state.update(stage=stage,updated_utc=datetime.now(timezone.utc).isoformat(),**extra)
        tmp=root/'status.tmp';tmp.write_text(json.dumps(state,indent=2)+'\n');tmp.replace(root/'status.json')
    def matlab(stage,code):
        for file,value in state['source_sha256'].items():assert sha(file)==value,('source changed',file)
        status(stage,status='running')
        cmd=['matlab','-singleCompThread','-batch',"cd('"+str(P)+"');addpath('tests');"+code]
        env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        with (root/(stage+'.log')).open('w') as out:
            process=subprocess.Popen(cmd,stdout=out,stderr=subprocess.STDOUT,env=env)
            status(stage,matlab_pid=process.pid)
            rc=process.wait()
        state['last_exit_code']=rc
        if rc:raise RuntimeError(stage+' MATLAB exit '+str(rc))
        for file,value in state['source_sha256'].items():assert sha(file)==value,('source changed',file)
    try:
        destinations={name:PUBLIC/f'DOTLRT_TB_{SCENE}_MPH_G16_{suffix}.mat'
                      for name,suffix in [('rain','RainTwoMoment'),('cloud','CloudGamma')]}
        assert all(not d.exists() for d in destinations.values()),'Preserve existing destination'
        # Fail before expensive RT if the reviewed small-sample integration did not pass.
        check=json.loads((P/'tests/liquid_scene_integration_inputfix_20261106_v2/summary.json').read_text());assert check['passed']
        runtime=json.loads((P/'logs/liquid_scene_runtime_20261106.json').read_text())
        assert sha(runtime['production'])==runtime['production_sha256']
        assert sha(runtime['runtime'])==runtime['runtime_sha256']
        sources=list((P/'tests').glob('liquid_scene_*.m'))+[P/'tests/run_liquid_psd_scene.m',P/'tests/merge_liquid_control.m',
            P/'tests/private/liquid_psd_parameters.m',P/'tests/private/liquid_psd_input.m',Path(runtime['production']),
            P/'analysis/run_liquid_full_scene.py',P/'analysis/compare_liquid_scene.py',
            P/'mex/mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64']
        state['source_sha256']={str(file):sha(file) for file in sources}
        old=PUBLIC/f'DOTLRT_TB_{SCENE}_MPH_G16.mat';old_sha=sha(old)
        low=root/'baseline_low'
        matlab('baseline_low',"r=run_liquid_psd_scene('control','"+str(low)+"',[],32,1:2);")
        lowfile=next(low.glob('DOTLRT_TB_*.mat'))
        control=root/f'DOTLRT_TB_{SCENE}_MPH_G16_LiquidControl_F1065.mat'
        matlab('baseline_merge',"merge_liquid_control('"+str(lowfile)+"','"+str(root)+"');")
        reference=load(control);state['products']['Control']=str(control)
        for mode in ['rain','cloud']:
            folder=root/mode
            matlab(mode,"r=run_liquid_psd_scene('"+mode+"','"+str(folder)+"',[],32);")
            file=next(folder.glob('DOTLRT_TB_*.mat'));candidate=load(file)
            assert candidate['input_identity']==reference['input_identity']
            for key in ['obs','valid','raw_valid']:
                assert np.array_equal(candidate[key],reference[key],equal_nan=True), (mode,key)
            assert all(np.array_equal(a,b,equal_nan=True) for a,b in zip(candidate['coordinates'],reference['coordinates']))
            verify_choices(control,file)
            with h5py.File(file,'r') as f:assert f['TbMap'].shape==(26,100,492)
            dest=destinations[mode];assert not dest.exists()
            # Copy to a fresh inode and publish atomically without overwriting any path.
            tmp=dest.with_name('.'+dest.name+'.liquid_partial_'+str(os.getpid()))
            assert not tmp.exists();shutil.copyfile(file,tmp);assert sha(tmp)==sha(file)
            os.link(tmp,dest);tmp.unlink()
            state['published'][mode]=dict(file=str(dest),sha256=sha(dest));state['products'][mode]=str(dest)
            file.unlink()  # This supervisor's now-verified duplicate only.
            status(mode+'_validated_and_published')
        assert sha(old)==old_sha,'Original G16 changed'
        files={'Control':control,'RainTwoMoment':destinations['rain'],'CloudGamma':destinations['cloud']}
        result=compare(files,root)
        lowfile.unlink()  # Successful baseline is fully embedded in the combined control.
        status('complete',status='complete',matlab_pid=None,metrics=str(root/'metrics.json'),summary=result['models'])
    except Exception as exc:
        status('failed',status='failed',error=repr(exc));raise


if __name__=='__main__':
    main()
