"""Check h direction, cold-tail gates and rejection of changed masks/inputs."""
from pathlib import Path
import sys
import tempfile
import unittest
import h5py
import numpy as np

P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P/'analysis'))
from compare_liquid_scene import compare


class CompareLiquid(unittest.TestCase):
    def test_identical_and_shifted_distributions(self):
        with tempfile.TemporaryDirectory(dir=str(P/'tests')) as work:
            folder=Path(work);files={}
            base=np.linspace(180,290,49200).reshape(100,492)
            obs=np.repeat(base[None],26,axis=0)
            for name,shift in [('Control',0),('RainTwoMoment',2),('CloudGamma',0)]:
                file=folder/(name+'.mat');files[name]=file
                with h5py.File(file,'w') as f:
                    f['TbMap']=obs+shift;f['TbMap_raw']=obs+shift
                    f['valid_mask']=np.ones(obs.shape,dtype=np.uint8);f['valid_mask_raw']=np.ones(obs.shape,dtype=np.uint8)
                    f['TA_MWRI_imag']=obs[:10];f['TA_MWRI_sound']=obs[10:]
                    for key in ['Lat_MWRI_imag','Long_MWRI_imag','Lat_MWRI_sound','Long_MWRI_sound']:f[key]=base
                    f['meta_out/nfail']=np.array([[0.]])
                    f['meta_out/run_config/scene_inputs']=np.array([ord(c) for c in 'same_input'],dtype=np.uint16)
            r=compare(files,folder/'metrics');self.assertEqual(r['models']['Control']['mean_h_26'],0)
            self.assertEqual(r['models']['CloudGamma']['mean_h_26'],0)
            self.assertGreater(r['models']['RainTwoMoment']['mean_h_26'],0)
            self.assertEqual(r['models']['CloudGamma']['cold_pass_count'],6)
            self.assertFalse(r['models']['RainTwoMoment']['high_mean_and_cold_pass'])
            with h5py.File(files['RainTwoMoment'],'r+') as f:f['valid_mask'][0,0,0]=0
            with self.assertRaises(AssertionError):compare(files,folder/'reject')


if __name__=='__main__':unittest.main()
