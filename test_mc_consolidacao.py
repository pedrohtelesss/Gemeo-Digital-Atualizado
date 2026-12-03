import unittest
import numpy as np
import pandas as pd
from consolidar_mc_anual import samples,wilson,quantile_ci,add_ref
class TestConsolidacao(unittest.TestCase):
    def test_prefix(self):
        a=samples(64,2026120309);b=samples(128,2026120309);pd.testing.assert_frame_equal(a,b.iloc[:64].reset_index(drop=True));np.testing.assert_allclose(a[['p','i','z']].sum(axis=1),1.)
    def test_intervals(self):
        self.assertAlmostEqual(wilson(256,256)[0],.9852161435741286,10);self.assertAlmostEqual(wilson(0,256)[0],0.);lo,hi=quantile_ci(np.arange(1024));self.assertTrue(lo<=np.quantile(np.arange(1024),.95)<=hi)
    def test_energy_reference(self):
        d=pd.DataFrame([dict(draw=0,peak_proxy_mva=17,policy='fixed',energy_mwh=105,age_kraft_h=1.,screen=True,strict=True),dict(draw=0,peak_proxy_mva=17,policy='seasonal',energy_mwh=103,age_kraft_h=1.,screen=True,strict=True)])
        g=add_ref(d);self.assertTrue(g.loc[g.policy=='fixed','screen_equiv99'].item());self.assertFalse(g.loc[g.policy=='seasonal','screen_equiv99'].item())
if __name__=='__main__':unittest.main()
