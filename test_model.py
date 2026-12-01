import unittest
import numpy as np
from model import Config, Model

class TestModel(unittest.TestCase):
    def test_balances(self):
        for fluid in ('ParaHydrogen','Hydrogen','Nitrogen'):
            with self.subTest(fluid=fluid):
                model=Model(Config(fluid=fluid,n=5,duration=2,dt=1))
                df=model.solve()
                np.testing.assert_allclose(df.x_gas+df.x_liquid,1)
                np.testing.assert_allclose(df.liquid_kg_s+df.gas_kg_s,df.mdot_kg_s)
                self.assertAlmostEqual(df.Q_W.sum(),df.mdot_kg_s.iloc[-1]*(df.h_J_kg.iloc[-1]-model.hin),places=5)
                self.assertAlmostEqual(model.profile(df.mdot_kg_s.iloc[-1])[0],model.c.pin-model.c.pout,delta=2.)
                tr,w=model.transient()
                self.assertEqual(tr.time_s.iloc[-1],2)
                self.assertLess(w.iloc[-1].mean(),w.iloc[0].mean())
    def test_pressure_validation(self):
        with self.assertRaises(ValueError): Model(Config(pin=1e5,pout=2e5))
if __name__=='__main__': unittest.main()
