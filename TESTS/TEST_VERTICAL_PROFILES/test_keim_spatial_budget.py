"""Check the integral and local spatial energy diagnostic independently."""
import unittest
import tempfile
from pathlib import Path
import numpy as np
from run_keim_spatial_validation import (DURATION, GRIDS, OUTPUT_INTERVALS, energy_budget,
                                         initial_primitives, write_initial_snapshot)
import run_validation  # Resolve the canonical example preparation module.
from create_example import prepare
from keim_spatial_energy import RHO, CP, T


class SpatialBudgetTest(unittest.TestCase):
    def test_independent_primitive_perturbations(self):
        x = np.array([0.,200.,400.])
        background = np.array([0.6,20.,0.0005])
        for experiment,index,amplitude in (("S1",0,0.12),("S2",1,2.),("S3",2,0.0001)):
            v = initial_primitives(x,experiment)
            target = background.copy()
            target[index] += amplitude
            np.testing.assert_allclose(v[1],target,rtol=0,atol=1e-14)
            np.testing.assert_allclose(v[[0,2]],np.tile(background,(2,1)),rtol=0,atol=1e-14)

    def test_conservative_initial_text_contract(self):
        for experiment in ("S2","S3"):
            with tempfile.TemporaryDirectory() as tmp:
                case = Path(tmp)
                prepare(case,"uniform",200,"spatial")
                v = write_initial_snapshot(case,200,experiment,"uniform",None)
                path = case/"INITIAL_CONDITIONS/initial_0000.q_2d"
                lines = path.read_text().splitlines()
                self.assertEqual(len(lines),201)
                self.assertEqual(lines[-1],"")
                self.assertTrue(all(len(line)==140 for line in lines[:-1]))
                q = np.array([[float(line[i:i+20]) for i in range(0,140,20)]
                              for line in lines[:-1]])
                ms = v[:,0]*v[:,2]*RHO[0]
                ma = v[:,0]*(1-v[:,2])*RHO[1]
                np.testing.assert_allclose(q[:,2],ms+ma,rtol=1e-12)
                np.testing.assert_allclose(q[:,3],(ms+ma)*v[:,1],rtol=1e-12)
                np.testing.assert_allclose(q[:,5],T*(CP[0]*ms+CP[1]*ma),rtol=1e-12)
                np.testing.assert_allclose(q[:,6],ms,rtol=1e-12)
                inp = (case/"IMEX_SfloW2D.inp").read_text()
                self.assertIn("initial_0000.q_2d",inp)
                self.assertNotIn("&INITIAL_PARAMETERS",inp)
                self.assertFalse((case/"INITIAL_CONDITIONS/thickness.asc").exists())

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
