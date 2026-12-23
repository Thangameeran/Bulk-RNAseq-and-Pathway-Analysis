import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from bulk import align,bh,log_cpm,differential,enrich
import numpy as np
import pandas as pd
class BulkTests(unittest.TestCase):
    def setUp(self):
        self.c=pd.DataFrame({'g1':[100,110,120,10,13,15],'g2':[20,25,27,100,110,120],'g3':[20,21,25,22,23,24]},index=list('abcdef'))
        self.m=pd.DataFrame({'group':['A']*3+['B']*3},index=self.c.index)
        self.s=pd.DataFrame({'pathway':['p','p','q'],'gene':['g1','g2','outside']})
    def test_bh(self): np.testing.assert_allclose(bh([.04,.01,.03]),[.04,.03,.04])
    def test_invalid_p(self):
        with self.assertRaises(ValueError): bh([1.1])
    def test_reorder(self): self.assertTrue(align(self.c,self.m.iloc[::-1])[1].index.equals(self.c.index))
    def test_mismatch(self):
        with self.assertRaises(ValueError): align(self.c,self.m.iloc[:-1])
    def test_fractional(self):
        with self.assertRaises(ValueError): align(self.c.astype(float)+.1,self.m)
    def test_negative(self):
        with self.assertRaises(ValueError): align(self.c-1000,self.m)
    def test_zero_library(self):
        c=self.c.copy(); c.iloc[0]=0
        with self.assertRaises(ValueError): align(c,self.m)
    def test_cpm(self): np.testing.assert_allclose((2**log_cpm(self.c)-1).sum(axis=1),1e6)
    def test_direction(self):
        d,_=differential(self.c,self.m); self.assertGreater(d.set_index('gene').loc['g1','delta_mean_log2_cpm'],0)
    def test_filter(self):
        c=self.c.assign(tiny=1); d,x=differential(c,self.m); self.assertNotIn('tiny',d.gene.tolist()); np.testing.assert_allclose(x.g1,log_cpm(c).g1)
    def test_universe(self):
        d,_=differential(self.c,self.m); e=enrich(d,self.s); self.assertEqual(set(e.pathway),{'p'}); self.assertTrue((e.universe_size==3).all())
    def test_duplicate_membership(self):
        d,_=differential(self.c,self.m)
        with self.assertRaises(ValueError): enrich(d,pd.concat([self.s,self.s]))
    def test_no_selected(self):
        d,_=differential(self.c,self.m); e=enrich(d,self.s,effect_cutoff=100); self.assertTrue((e.p_value==1).all())
if __name__=='__main__': unittest.main()
