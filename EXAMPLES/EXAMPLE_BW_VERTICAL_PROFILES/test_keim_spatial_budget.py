"""Check the integral and local spatial energy diagnostic independently."""
import unittest
import numpy as np
from run_keim_spatial_validation import DURATION, GRIDS, OUTPUT_INTERVALS, energy_budget


class SpatialBudgetTest(unittest.TestCase):
    def test_exact_grid(self):
        for _,steps in GRIDS:
            dt = DURATION/steps
            t = 0.
            for i in range(steps):
                t += dt
                self.assertEqual(t,(i+1)*dt)
            self.assertEqual(t,DURATION)
            self.assertEqual((steps//OUTPUT_INTERVALS)*dt,DURATION/OUTPUT_INTERVALS)

    def test_linear_manufactured_balance(self):
        t = np.linspace(0,1,9)
        x = np.arange(5)+0.5
        a = np.zeros((len(t),len(x),8))
        # E_t=3, F_x=2, drag=-1, R_sp=6.
        a[:,:,0] = 10+3*t[:,None]+0*x
        a[:,:,1] = 2*x
        a[:,:,2] = -1
        a[:,:,3] = 6
        a[:,:,4] = 2
        a[:,:,5] = 6
        b = np.tile([0.,10.],(len(t),1))
        budget,local = energy_budget(t,1.,a,b)
        np.testing.assert_allclose(budget["residual"],0,atol=1e-12)
        np.testing.assert_allclose(local,0,atol=1e-12)
        self.assertAlmostEqual(budget["drag_closure"][-1],5.)

    def test_constant_drag_balance(self):
        t = np.linspace(0,1,9)
        a = np.zeros((len(t),3,8))
        a[:,:,0] = 4-t[:,None]
        a[:,:,2] = -1
        a[:,:,4] = np.nan  # uniform closure has no prescribed shear profile
        b = np.zeros((len(t),2))
        budget,local = energy_budget(t,1.,a,b)
        np.testing.assert_allclose(budget["residual"],0,atol=1e-12)
        np.testing.assert_allclose(local,0,atol=1e-12)
        self.assertNotIn("shear_transfer",budget)

    def test_nonzero_residual_sign(self):
        t = np.linspace(0,1,5)
        a = np.zeros((len(t),3,8))
        a[:,:,0] = 2+t[:,None]
        b = np.zeros((len(t),2))
        budget,local = energy_budget(t,1.,a,b)
        self.assertAlmostEqual(budget["residual"][-1],3.)
        np.testing.assert_allclose(local,1.)


if __name__=="__main__":
    unittest.main()
